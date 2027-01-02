"""Protein structure scoring and geometry. Coordinates are whole thousandths of an angstrom."""
import copy
import math
import os
import subprocess
import tempfile
import warnings
from pathlib import Path

import Bio
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from DockQ import DockQ as dockq
from importlib.metadata import version

from .adapter import Control, campaign
from .protein import SIDE, compare, sound
from .receipts import sha256

BACKBONE = ("N", "CA", "C", "O")
NUCLEIC = {"A", "C", "G", "U", "I", "N", "DA", "DC", "DG", "DT", "DU", "DI"}
RADIUS = dict(C=1.70, N=1.55, O=1.52, S=1.80, SE=1.90)
# Bonds from the carbonyl carbon or the amide nitrogen to nearby atoms of the same residue.
TO_C, TO_N = dict(C=0, O=1, OXT=1, CA=1, N=2, CB=2), dict(N=0, CA=1, C=2, CB=2, O=3)


def versions():
    tool = Path(__file__).resolve().parents[1]/"build/bin/USalign"
    return dict(biopython=Bio.__version__, numpy=np.__version__, dockq=version("dockq"),
                usalign_sha256=sha256(tool) if tool.is_file() else "missing")


def heavy(chain):
    """Heavy atoms of each residue, each once. Of alternative positions it keeps the chain's most occupied letter,
    so neighbours stay consistent and the letters themselves do not matter."""
    share, loose, every = {}, {}, [(r, a) for r in chain for a in r.get_unpacked_list() if a.element not in ("H", "D")]
    for _, a in every:
        letter = a.get_altloc().upper()
        share[letter], loose[letter] = share.get(letter, 0)+(a.get_occupancy() or 0), loose.get(letter, 0)+(a.get_bfactor() or 0)
    # A tie goes to the lower B-factors, then to file order.
    order = {k: n for n, k in enumerate(sorted(share, key=lambda k: (-round(share[k], 1), round(loose[k]))))}
    best = {}
    for r, a in every:
        mine = best.setdefault(id(r), {})
        if a.id not in mine or order[a.get_altloc().upper()] < order[mine[a.id].get_altloc().upper()]:
            mine[a.id] = a
    spare = {}  # Backbone ends in the other arrangements, for residues that are not present in all of them.
    for r, a in every:
        if a.id in ("C", "N") and best[id(r)][a.id] is not a:
            spare.setdefault(id(r), []).append(a)
    return [(r, list(best.get(id(r), {}).values()), spare.get(id(r), [])) for r in chain]


def point(a):
    return [a.id, a.element, *(int(round(float(x)*1000)) for x in a.coord)]


def read(path):
    """Read one model. Returns (structure, code). Protein goes in chains, ligands and water in other."""
    parser = MMCIFParser(QUIET=True) if str(path).lower().endswith(".cif") else PDBParser(QUIET=True, PERMISSIVE=False)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            models = list(parser.get_structure("x", str(path)))
        if len(models) != 1:
            return None, "unverified_model_count"
        chains, other = [], []
        for chain in models[0]:
            protein, rest = [], []
            for r, kept, spare in heavy(chain):
                atoms = [point(a) for a in kept]
                # A modified residue inside the chain, such as MSE, is still protein.
                inside = (r.id[0] == " " and r.resname.strip() not in NUCLEIC) or {"N", "CA", "C", "O"} <= {a[0] for a in atoms}
                row = dict(number=r.id[1], insertion=r.id[2].strip(), name=r.resname, atoms=atoms)
                letters = {a.get_altloc().strip().upper() for a in kept if a.id in BACKBONE} - {""}
                if inside and letters:
                    row |= dict(letter=min(letters), spare=[[a.get_altloc().strip().upper(), *point(a)] for a in spare])
                (protein if inside else rest).append(row)
            for group, found in ((chains, protein), (other, rest)):
                if found:
                    group.append(dict(id=chain.id, residues=found))
    except Exception:
        return None, "unreadable"
    return (dict(chains=chains, other=other), None) if chains else (None, "unverified_no_protein")


def sorted_atoms(s):
    """The same structure with everything in one fixed order, for comparing two files."""
    return {k: [dict(c, residues=sorted((dict(r, atoms=sorted(r["atoms"])) for r in c["residues"]),
                                        key=lambda r: (r["number"], r["insertion"], r["name"])))
                for c in sorted(s.get(k, []), key=lambda c: c["id"])] for k in ("chains", "other")}


def agree(a, b):
    """Same atoms in both files. mmCIF keeps more digits, so the last one may round differently."""
    def table(s):
        return [(k, c["id"], r["number"], r["insertion"], r["name"], x[0], x[1], x[2:])
                for k, chains in sorted_atoms(s).items() for c in chains for r in c["residues"] for x in r["atoms"]]
    p, q = table(a), table(b)
    return len(p) == len(q) and all(x[:-1] == y[:-1] and max(abs(i-j) for i, j in zip(x[-1], y[-1])) <= 1 for x, y in zip(p, q))


def pdb_text(s):
    lines, serial = [], 0
    for chain in s["chains"]:
        for r in chain["residues"]:
            for name, el, x, y, z in r["atoms"]:
                serial += 1
                label = f" {name:<3}" if len(name) < 4 and len(el) == 1 else f"{name:<4}"
                lines.append(f"ATOM  {serial:5d} {label} {r['name']:>3} {chain['id']}{r['number']:4d}"
                             f"{r['insertion'] or ' '}   {x/1000:8.3f}{y/1000:8.3f}{z/1000:8.3f}"
                             f"  1.00  0.00          {el:>2}")
        serial += 1
        lines.append(f"TER   {serial:5d}      {r['name']:>3} {chain['id']}{r['number']:4d}")
    return "\n".join(lines + ["END", ""])


def ordered(s):
    """US-align's complex mode pairs chains by file position, so both files need the same order."""
    return dict(chains=[dict(c, residues=sorted(c["residues"], key=lambda r: (r["number"], r["insertion"])))
                        for c in sorted(s["chains"], key=lambda c: c["id"])])


def alphas(s):
    return {(c["id"], r["number"], r["insertion"]): (r["name"], a[2:]) for c in s["chains"]
            for r in c["residues"] for a in r["atoms"] if a[0] == "CA"}


def superpose(P, Q):
    """Least-squares rotation (Kabsch) without reflection. Inputs and result in angstrom."""
    a, b = P-P.mean(0), Q-Q.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    return float(np.sqrt(np.mean(np.sum((a @ (u @ vt) - b)**2, axis=1))))


def usalign(tool, model, native, chains):
    """TM-score with residues paired by number, and by chain for a complex. No free realignment."""
    mode = ["-TMscore", "1"] if chains == 1 else ["-TMscore", "2", "-ter", "1"]
    done = subprocess.run([str(tool), model, native, *mode, "-outfmt", "2"], capture_output=True, text=True,
                          timeout=60, env=dict(PATH="/usr/bin:/bin", LC_ALL="C"))
    rows = [line.split("\t") for line in done.stdout.splitlines() if line and not line.startswith("#")]
    if done.returncode or len(rows) != 1 or len(rows[0]) != 11:
        return None
    r = rows[0]
    return dict(tm=float(r[3]), rmsd=float(r[4]), native_length=int(r[9]), aligned=int(r[10]))


def score(packet, root):
    tol, codes, got = packet["tolerances"], [], {}
    native, model = packet["native"], packet["model"]
    tool = Path(root)/"build/bin/USalign"
    a, b = alphas(model), alphas(native)
    if {k: v[0] for k, v in a.items()} != {k: v[0] for k, v in b.items()}:
        # Scores on wrongly paired residues would look meaningful, so none are produced.
        return ["residue_mapping"], dict(model_residues=len(a), native_residues=len(b))
    keys = sorted(b)
    got["rmsd_angstrom"] = superpose(*(np.array([m[k][1] for k in keys], dtype=float)/1000 for m in (a, b)))
    if got["rmsd_angstrom"] > tol["rmsd_angstrom"]:
        codes.append("rmsd")
    # The scores above see one atom per residue. This sees every atom, ligand and water.
    every = compare(model, native)
    moved = [f"{p} {d:.2f}" for p, d in every.pop("moved") if d > tol["atom_angstrom"]]
    got["every_atom"] = dict(every, moved=moved)
    codes += ["atoms_missing"]*bool(every["missing"]) + ["atoms_added"]*bool(every["added"]) + ["atom_moved"]*bool(moved)
    with tempfile.TemporaryDirectory() as tmp:
        files = [os.path.join(tmp, n) for n in ("model.pdb", "native.pdb")]
        for f, s in zip(files, (model, native)):
            Path(f).write_text(pdb_text(ordered(s)))
        if not tool.is_file():
            codes.append("unverified_usalign_missing")
        elif sha256(tool) != packet["usalign_sha256"]:
            codes.append("unverified_usalign_changed")
        else:
            tm = usalign(tool, *files, len(native["chains"]))
            if tm is None or tm["native_length"] != len(b):
                codes.append("unverified_tm_score")
            else:
                got["tm_score"], got["usalign_rmsd_angstrom"], got["usalign_pairs"] = tm["tm"], tm["rmsd"], tm["aligned"]
                if tm["tm"] < tol["tm_score"]:
                    codes.append("tm_score")
                # US-align prints two decimals, so half a unit of rounding is allowed on top.
                if tm["aligned"] == len(b) and abs(tm["rmsd"]-got["rmsd_angstrom"]) > tol["rmsd_methods_angstrom"]:
                    codes.append("rmsd_methods")
        if "dockq" in packet["require"]:
            ids = [c["id"] for c in native["chains"]]
            if len(ids) < 2:
                codes.append("unverified_dockq_not_applicable")
            else:
                found, _ = dockq.run_on_all_native_interfaces(
                    dockq.load_PDB(files[0]), dockq.load_PDB(files[1]), chain_map={i: i for i in ids})
                if not found:
                    codes.append("unverified_dockq_no_interface")
                else:
                    got["dockq"] = {k: {n: float(v[n]) for n in ("DockQ", "fnat", "iRMSD", "LRMSD")}
                                    for k, v in sorted(found.items())}
                    if min(v["DockQ"] for v in got["dockq"].values()) < tol["dockq"]:
                        codes.append("dockq")
    return codes, got


def apart(a, b):
    """Two residues kept in different arrangements, which never exist at the same time."""
    return bool(a.get("letter") and b.get("letter") and a["letter"] != b["letter"])


def label(chain, r, atom):
    return f"{chain}:{r['name']}{r['number']}{r['insertion']}:{atom}"


def contacts(s, allow, polar):
    """Overlapping heavy atoms in different residues, leaving out bonded neighbours and disulfides."""
    atoms = [(ci, ri, c["id"], r, a) for ci, c in enumerate(s["chains"])
             for ri, r in enumerate(c["residues"]) for a in r["atoms"]]
    X = np.array([a[4][2:] for a in atoms], dtype=float)/1000
    last = [len(c["residues"])-1 for c in s["chains"]]
    ring = []
    for c in s["chains"]:
        ends = [[a[2:] for a in c["residues"][i]["atoms"] if a[0] == n] for i, n in ((0, "N"), (-1, "C"))]
        ring.append(len(c["residues"]) > 2 and all(ends) and 1150 <= math.dist(ends[0][0], ends[1][0]) <= 1600)
    out, unknown = set(), sorted({a[4][1] for a in atoms}-RADIUS.keys())
    for i in range(len(atoms)-1):
        d = np.sqrt(np.sum((X[i+1:]-X[i])**2, axis=1))
        for j in np.flatnonzero(d < 3.6)+i+1:
            (c1, r1, n1, R1, A), (c2, r2, n2, R2, B), gap = atoms[i], atoms[j], float(d[j-i-1])
            if (c1, r1) == (c2, r2) or A[1] in unknown or B[1] in unknown or apart(R1, R2):
                continue
            if c1 == c2 and r2 == r1+1:
                near = dict(TO_N, **(dict(CD=1, CG=2) if R2["name"] == "PRO" else {}))
                if TO_C.get(A[0], 9)+1+near.get(B[0], 9) <= 4:
                    continue
            if A[0] == B[0] == "SG" and 1.9 <= gap <= 2.2:
                continue
            # A modified residue may be bonded to anything, through any atom.
            if gap <= 1.7 and not {R1["name"], R2["name"]} <= SIDE.keys():
                continue
            # A ring-shaped chain: its last residue is bonded to its first.
            if c1 == c2 and r1 == 0 and r2 == last[c1] and ring[c1] and TO_N.get(A[0], 9)+1+TO_C.get(B[0], 9) <= 4:
                continue
            limit = polar if {A[1], B[1]} <= {"N", "O"} else allow
            if RADIUS[A[1]]+RADIUS[B[1]]-gap > limit:
                out.add(" ".join(sorted((label(n1, R1, A[0]), label(n2, R2, B[0])))))
    return sorted(out), unknown


def geometry(packet, _root=None):
    lim, codes, s = packet["limits"], [], packet["model"]
    bonds, broken = [], []
    for c in s["chains"]:
        for r in c["residues"]:
            if not set(BACKBONE) <= {a[0] for a in r["atoms"]}:
                codes.append("unverified_backbone_missing")
        for left, right in zip(c["residues"], c["residues"][1:]):
            if right["number"]-left["number"] not in (0, 1):
                codes.append("unverified_chain_gap")
                continue
            p = [a[2:] for a in left["atoms"] if a[0] == "C"]
            q = [a[2:] for a in right["atoms"] if a[0] == "N"]
            if apart(left, right):  # Measure both ends in one arrangement.
                p2 = [a[3:] for a in left["spare"] if a[:2] == [right["letter"], "C"]]
                q2 = [a[3:] for a in right["spare"] if a[:2] == [left["letter"], "N"]]
                p, q = (p2, q) if p2 else (p, q2)
                if not (p and q):
                    codes.append("unverified_alternative_link")
                    continue
            if p and q:
                bonds.append(math.dist(p[0], q[0])/1000)
                if not {left["name"], right["name"]} <= SIDE.keys() and bonds[-1] > lim["peptide_max_angstrom"]:
                    codes.append("unverified_modified_link")  # It may be linked through another atom.
                elif not lim["peptide_min_angstrom"] <= bonds[-1] <= lim["peptide_max_angstrom"]:
                    broken.append(label(c["id"], left, "C")+" "+label(c["id"], right, "N"))
    found, unknown = contacts(s, lim["overlap_angstrom"], lim["polar_overlap_angstrom"])
    new = sorted(set(found)-set(packet["known_contacts"]))
    codes += ["peptide_bond"]*bool(broken) + ["clash"]*bool(new) + ["unverified_element"]*bool(unknown)
    faults, notes = sound(s, lim)
    codes += faults
    return codes, dict(faults=faults, notes=notes, peptide_bonds=len(bonds), shortest=min(bonds, default=None), longest=max(bonds, default=None),
                       broken=broken, contacts=len(found), new_contacts=new)


# Edits -------------------------------------------------------------------------------------------

def transform(s, R, shift=(0, 0, 0), chains=None, start=0, atoms=None):
    """Move selected atoms. Rounds back to thousandths, as a PDB file would."""
    s = copy.deepcopy(s)
    for c in s["chains"] + (s.get("other", []) if chains is None and not start and atoms is None else []):
        if chains is None or c["id"] in chains:
            for r in c["residues"][start:]:
                for a, k in [(a, 2) for a in r["atoms"]] + [(a, 3) for a in r.get("spare", [])]:
                    if atoms is None or a[k-2] in atoms:
                        a[k:] = [int(round(v)) for v in (R @ np.array(a[k:], dtype=float) + np.array(shift)*1000)]
    return s


def turn(degrees, axis):
    u = np.array(axis, dtype=float)/np.linalg.norm(axis)
    K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    t = math.radians(degrees)
    return np.eye(3)+math.sin(t)*K+(1-math.cos(t))*K@K


I3 = np.eye(3)


def centre(chain):
    return np.mean([a[2:] for r in chain["residues"] for a in r["atoms"]], axis=0)/1000


def score_controls(packet):
    n = packet["native"]
    complex_ = len(n["chains"]) > 1
    every = "atom_moved+dockq+rmsd+tm_score" if complex_ else "atom_moved+rmsd+tm_score"
    first = n["chains"][0]["id"]
    half = len(n["chains"][0]["residues"])//2
    bent = transform(n, turn(60, (1, 2, 3)), chains=[first], start=half)
    swapped = copy.deepcopy(n)
    rs = swapped["chains"][0]["residues"]
    i = next(k for k in range(5, len(rs)) if rs[k]["name"] != rs[5]["name"])
    rs[5]["name"], rs[i]["name"] = rs[i]["name"], rs[5]["name"]
    shifted = copy.deepcopy(n)
    for r in shifted["chains"][0]["residues"]:
        r["number"] += 1
    mirror = transform(n, np.diag([1, 1, -1]))
    k = next(k for k, r in enumerate(rs) if r["name"] in ("LYS", "ARG", "GLU", "GLN"))
    def side(change):
        s = copy.deepcopy(n)
        r = s["chains"][0]["residues"][k]
        r["atoms"] = [x for a in r["atoms"] for x in ([a] if a[0] in (*BACKBONE, "CB") else change(a))]
        return s
    dry = dict(n, other=[dict(c, residues=c["residues"][1:]) for c in n["other"]])
    faults = [
        ("Side chain cut off", ("model",), side(lambda a: []), "atoms_missing"),
        ("Side chain moved half an angstrom", ("model",), side(lambda a: [[a[0], a[1], a[2]+500, a[3], a[4]]]), "atom_moved"),
        ("One ligand or water deleted", ("model",), dry, "atoms_missing"),
        ("Coordinates kept to two decimals", ("model",), dict(
            {g: [dict(c, residues=[dict(r, atoms=[[*a[:2], *(round(v, -1) for v in a[2:])] for a in r["atoms"]]) for r in c["residues"]])
                 for c in n[g]] for g in ("chains", "other")}), "verified"),
        ("Half of a chain swung 60 degrees", ("model",), bent, every),
        ("Mirror image", ("model",), mirror, every),
        ("Two residue names swapped", ("model",), swapped, "residue_mapping"),
        ("Residue numbers off by one", ("model",), shifted, "residue_mapping"),
        ("Scoring program differs from its pin", ("usalign_sha256",), "0"*64, "unverified_usalign_changed"),
        ("Rotated and moved", ("model",), transform(n, turn(73, (3, -1, 2)), (12.5, -7.25, 30)), "verified"),
    ]
    if complex_:
        a, b = n["chains"][:2]
        away = centre(b)-centre(a)
        relabel = copy.deepcopy(n)
        relabel["chains"][0]["id"], relabel["chains"][1]["id"] = b["id"], a["id"]
        faults += [
            ("One chain moved 10 angstrom", ("model",),
             transform(n, I3, 10*away/np.linalg.norm(away), chains=[b["id"]]), every),
            ("Chain names exchanged", ("model",), relabel, "residue_mapping"),
            ("Chains listed in the other order", ("model",), dict(n, chains=n["chains"][::-1]), "verified"),
        ]
    else:
        faults.append(("Interface score asked of one chain", ("require",), ["rmsd", "tm_score", "dockq"],
                       "unverified_dockq_not_applicable"))
    return [Control(*f) for f in faults]


def geometry_controls(packet):
    s = packet["model"]
    c = s["chains"][0]
    half = len(c["residues"])//2
    # Pull the second half away along the line between the halves, so only the joint breaks.
    parts = [dict(residues=c["residues"][:half]), dict(residues=c["residues"][half:])]
    away = centre(parts[1])-centre(parts[0])
    apart = transform(s, I3, 40*away/np.linalg.norm(away), chains=[c["id"]], start=half)
    clash = copy.deepcopy(s)
    rs = clash["chains"][0]["residues"]
    mover = next(r for r in rs if r["name"] in ("LYS", "ARG", "GLU", "GLN", "MET"))
    tip = mover["atoms"][[a[0] for a in mover["atoms"]].index("CG")]
    far = max(rs, key=lambda r: abs(r["number"]-mover["number"]))
    target = next(a for a in far["atoms"] if a[0] == "CA")
    tip[2:] = [target[2]+900, target[3], target[4]]
    nobackbone = copy.deepcopy(s)
    r = nobackbone["chains"][0]["residues"][half]
    r["atoms"] = [a for a in r["atoms"] if a[0] != "N"]
    i = next(i for i, r in enumerate(rs) if r["name"] == "ALA" and i > 3)
    def change(edit):
        t = copy.deepcopy(s)
        edit({a[0]: a for a in t["chains"][0]["residues"][i]["atoms"]}, t["chains"][0]["residues"][i]["atoms"])
        return t
    def reflect(at, _):
        p = {k: np.array(v[2:], dtype=float) for k, v in at.items()}
        up = np.cross(p["N"]-p["CA"], p["C"]-p["CA"])
        up /= np.linalg.norm(up)
        at["CB"][2:] = [int(round(v)) for v in p["CB"]-2*np.dot(p["CB"]-p["CA"], up)*up]
    def stretch(at, _):
        ca, cb = (np.array(at[k][2:], dtype=float) for k in ("CA", "CB"))
        at["CB"][2:] = [int(round(v)) for v in cb+500*(cb-ca)/np.linalg.norm(cb-ca)]
    flipped, longer = change(reflect), change(stretch)
    element = change(lambda at, _: at["CB"].__setitem__(1, "N"))
    twice = change(lambda at, atoms: atoms.append(list(at["CB"])))
    gap = copy.deepcopy(s)
    del gap["chains"][0]["residues"][half]
    faults = [
        ("Peptide bond pulled apart", ("model",), apart, "peptide_bond"),
        ("Side-chain atom pushed into another residue", ("model",), clash, "bond_length+clash"),
        ("Amino acid turned into its mirror image", ("model",), flipped, "handedness"),
        ("Bond stretched by half an angstrom", ("model",), longer, "bond_length"),
        ("Atom given the wrong element", ("model",), element, "element_name"),
        ("Atom listed twice", ("model",), twice, "repeated_atom"),
        ("Backbone atom missing", ("model",), nobackbone, "unverified_backbone_missing"),
        ("Residue missing", ("model",), gap, "unverified_chain_gap"),
        ("Rotated and moved", ("model",), transform(s, turn(73, (3, -1, 2)), (12.5, -7.25, 30)), "verified"),
        ("Atoms listed backwards", ("model",), dict(s, chains=[dict(c, residues=[
            dict(r, atoms=r["atoms"][::-1]) for r in c["residues"]]) for c in s["chains"]]), "verified"),
    ]
    return [Control(*f) for f in faults]


def load_entry(root, name):
    """Both file formats must give the same structure."""
    (a, x), (b, y) = (read(Path(root)/f"fixtures/structures/{name}.{ext}") for ext in ("pdb", "cif"))
    codes = [c for c in (x, y) if c]
    return a, codes or ([] if agree(a, b) else ["format_disagreement"])


def run_scores(packet, root):
    out = []
    for e in packet["entries"]:
        s, codes = load_entry(root, e["id"])
        if codes:
            out.append(dict(name=e["id"], status="fail", baseline=dict(codes=codes), controls=None))
            continue
        p = dict(native=s, model=s, require=e["require"], tolerances=packet["tolerances"],
                 usalign_sha256=packet["usalign_sha256"])
        out.append(dict(name=e["id"], **campaign(p, score_controls(p), lambda q: score(q, root))))
    return out


def run_geometry(packet, root):
    out = []
    for e in packet["entries"]:
        s, codes = load_entry(root, e["id"])
        if codes:
            out.append(dict(name=e["id"], status="fail", baseline=dict(codes=codes), controls=None))
            continue
        p = dict(model=s, limits=packet["limits"], known_contacts=e["known_contacts"])
        out.append(dict(name=e["id"], **campaign(p, geometry_controls(p), geometry)))
    return out
