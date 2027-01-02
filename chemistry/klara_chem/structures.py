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
from .receipts import sha256

BACKBONE = ("N", "CA", "C", "O")
RADIUS = dict(C=1.70, N=1.55, O=1.52, S=1.80)
# Bonds from the carbonyl carbon or the amide nitrogen to nearby atoms of the same residue.
TO_C, TO_N = dict(C=0, O=1, OXT=1, CA=1, N=2, CB=2), dict(N=0, CA=1, C=2, CB=2, O=3)


def versions():
    tool = Path(__file__).resolve().parents[1]/"build/bin/USalign"
    return dict(biopython=Bio.__version__, numpy=np.__version__, dockq=version("dockq"),
                usalign_sha256=sha256(tool) if tool.is_file() else "missing")


def read(path):
    """Read one model of protein atoms. Returns (structure, code)."""
    parser = MMCIFParser(QUIET=True) if str(path).endswith(".cif") else PDBParser(QUIET=True, PERMISSIVE=False)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            models = list(parser.get_structure("x", str(path)))
    except Exception:
        return None, "unreadable"
    if len(models) != 1:
        return None, "unverified_model_count"
    chains = []
    for chain in models[0]:
        residues = []
        for r in chain:
            if r.id[0] != " ":
                continue
            atoms = []
            for a in r.get_unpacked_list():
                if a.element in ("H", "D") or a.get_altloc() not in (" ", "A"):
                    continue
                atoms.append([a.id, a.element, *(int(round(float(x)*1000)) for x in a.coord)])
            residues.append(dict(number=r.id[1], insertion=r.id[2].strip(), name=r.resname, atoms=atoms))
        if residues:
            chains.append(dict(id=chain.id, residues=residues))
    return (dict(chains=chains), None) if chains else (None, "unverified_no_protein")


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


def label(chain, r, atom):
    return f"{chain}:{r['name']}{r['number']}{r['insertion']}:{atom}"


def contacts(s, allow, polar):
    """Overlapping heavy atoms in different residues, leaving out bonded neighbours and disulfides."""
    atoms = [(ci, ri, c["id"], r, a) for ci, c in enumerate(s["chains"])
             for ri, r in enumerate(c["residues"]) for a in r["atoms"]]
    X = np.array([a[4][2:] for a in atoms], dtype=float)/1000
    out, unknown = set(), sorted({a[4][1] for a in atoms}-RADIUS.keys())
    for i in range(len(atoms)-1):
        d = np.sqrt(np.sum((X[i+1:]-X[i])**2, axis=1))
        for j in np.flatnonzero(d < 3.6)+i+1:
            (c1, r1, n1, R1, A), (c2, r2, n2, R2, B), gap = atoms[i], atoms[j], float(d[j-i-1])
            if (c1, r1) == (c2, r2) or A[1] in unknown or B[1] in unknown:
                continue
            if c1 == c2 and r2 == r1+1:
                near = dict(TO_N, **(dict(CD=1, CG=2) if R2["name"] == "PRO" else {}))
                if TO_C.get(A[0], 9)+1+near.get(B[0], 9) <= 4:
                    continue
            if A[0] == B[0] == "SG" and 1.9 <= gap <= 2.2:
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
            if p and q:
                bonds.append(math.dist(p[0], q[0])/1000)
                if not lim["peptide_min_angstrom"] <= bonds[-1] <= lim["peptide_max_angstrom"]:
                    broken.append(label(c["id"], left, "C")+" "+label(c["id"], right, "N"))
    found, unknown = contacts(s, lim["overlap_angstrom"], lim["polar_overlap_angstrom"])
    new = sorted(set(found)-set(packet["known_contacts"]))
    codes += ["peptide_bond"]*bool(broken) + ["clash"]*bool(new) + ["unverified_element"]*bool(unknown)
    return codes, dict(peptide_bonds=len(bonds), shortest=min(bonds, default=None), longest=max(bonds, default=None),
                       broken=broken, contacts=len(found), new_contacts=new)


# Edits -------------------------------------------------------------------------------------------

def transform(s, R, shift=(0, 0, 0), chains=None, start=0, atoms=None):
    """Move selected atoms. Rounds back to thousandths, as a PDB file would."""
    s = copy.deepcopy(s)
    for c in s["chains"]:
        if chains is None or c["id"] in chains:
            for r in c["residues"][start:]:
                for a in r["atoms"]:
                    if atoms is None or a[0] in atoms:
                        a[2:] = [int(round(v)) for v in (R @ np.array(a[2:], dtype=float) + np.array(shift)*1000)]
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
    every = "dockq+rmsd+tm_score" if complex_ else "rmsd+tm_score"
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
    faults = [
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
            ("Chains listed in the other order", ("model",), dict(chains=n["chains"][::-1]), "verified"),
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
    gap = copy.deepcopy(s)
    del gap["chains"][0]["residues"][half]
    faults = [
        ("Peptide bond pulled apart", ("model",), apart, "peptide_bond"),
        ("Side-chain atom pushed into another residue", ("model",), clash, "clash"),
        ("Backbone atom missing", ("model",), nobackbone, "unverified_backbone_missing"),
        ("Residue missing", ("model",), gap, "unverified_chain_gap"),
        ("Rotated and moved", ("model",), transform(s, turn(73, (3, -1, 2)), (12.5, -7.25, 30)), "verified"),
        ("Atoms listed backwards", ("model",), dict(chains=[dict(c, residues=[
            dict(r, atoms=r["atoms"][::-1]) for r in c["residues"]]) for c in s["chains"]]), "verified"),
    ]
    return [Control(*f) for f in faults]


def load_entry(root, name):
    """Both file formats must give the same structure."""
    (a, x), (b, y) = (read(Path(root)/f"fixtures/structures/{name}.{ext}") for ext in ("pdb", "cif"))
    codes = [c for c in (x, y) if c]
    return a, codes or ([] if a == b else ["format_disagreement"])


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
