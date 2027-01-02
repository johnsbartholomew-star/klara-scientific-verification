"""The parts of a PDB file that the structure checks do not read: every atom line, and the records around them.

Works on text, so it sees hydrogens, alternative positions, occupancies, B-factors and header records.
"""
import math
import re
from collections import Counter, defaultdict

import numpy as np

from .adapter import Control, campaign
from .protein import TWINS, fit, swaps

IONS = dict(CA="CA", ZN="ZN", MG="MG", NA="NA", K="K", CL="CL", BR="BR", IOD="I", MN="MN", FE="FE", FE2="FE", CU="CU", CU1="CU",
            NI="NI", CO="CO", CD="CD", HG="HG", F="F", LI="LI", CS="CS", SR="SR", BA="BA", PB="PB")
# These may be split over lines in any way, so only their words count.
PROSE = ("TITLE", "COMPND", "SOURCE", "KEYWDS", "EXPDTA", "AUTHOR", "CAVEAT")
SKIP = ("ATOM", "HETATM", "ANISOU", "TER", "CONECT", "MASTER", "END", "ENDMDL", "MODEL", "SCALE1", "SCALE2", "SCALE3",
        "SEQRES", "SSBOND", "CRYST1", "REMARK", "JRNL", *PROSE)
WATER = ("HOH", "WAT", "DOD", "H2O", "TIP", "TP3")


def parse(text):
    """Atoms and records, or None if an atom line cannot be read."""
    got = dict(atoms=[], seqres=defaultdict(list), disulfides=[], bonds=set(), cell=None, scale={}, remarks=defaultdict(list),
               lines=defaultdict(list), prose=defaultdict(str), counts={}, odd=[], ends=set())
    try:
        for line in text.splitlines():
            kind = line[:6].strip()
            if kind in ("ATOM", "HETATM"):
                xyz = np.array([float(line[i:i+8]) for i in (30, 38, 46)])
                got["atoms"].append(dict(
                    serial=line[6:11].strip(), name=line[12:16].strip(), alt=line[16].strip(), residue="HOH" if line[17:20].strip() in WATER else line[17:20].strip(),
                    chain=line[21], number=line[22:27].strip(), xyz=xyz, occupancy=float(line[54:60] or 1),
                    b=float(line[60:66] or 0), element=line[76:78].strip().upper(), charge=line[78:80].strip(),
                    het=kind == "HETATM", spread=None))
            elif kind == "ANISOU" and got["atoms"] and line[6:11].strip() == got["atoms"][-1]["serial"]:
                a, b, c, d, e, f = (int(line[i:i+7])/10000 for i in range(28, 70, 7))
                got["atoms"][-1]["spread"] = np.linalg.eigvalsh([[a, d, e], [d, b, f], [e, f, c]])  # The same after turning.
            elif kind == "TER" and got["atoms"]:
                got["ends"].add(len(got["atoms"]))
            elif kind == "ENDMDL":
                break
            elif kind == "SEQRES":
                got["counts"].setdefault(line[11], set()).add(int(line[13:17]))
                got["seqres"][line[11]] += line[19:70].split()
            elif kind == "SSBOND":
                ends = [(line[i], line[i+2:i+7].strip()) for i in (15, 29)]
                got["disulfides"].append((frozenset(ends), line[59:65].strip() == line[66:72].strip(), float(line[73:78] or 0)))
                if {line[11:14], line[25:28]} != {"CYS"}:
                    got["odd"].append(f"{line[11:14]} to {line[25:28]}")
            elif kind == "CONECT":
                serials = [line[i:i+5].strip() for i in range(6, len(line.rstrip()), 5)]
                got["bonds"] |= {frozenset((serials[0], s)) for s in serials[1:] if s and s != serials[0]}
            elif kind == "CRYST1":
                got["cell"] = [float(line[a:b]) for a, b in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))]
                got["lines"]["CRYST1"].append(line[55:70].replace(" ", ""))
            elif kind.startswith("SCALE"):
                got["scale"][kind[-1]] = [float(line[i:i+10]) for i in (10, 20, 30)]
            elif kind == "REMARK":
                got["remarks"][line[7:10].strip()].append(" ".join(line[10:].split()))
            if kind == "JRNL":
                got["prose"]["JRNL "+line[12:16].strip()] += re.sub(r"\s", "", line[18:80]).upper()
            if kind in PROSE:
                got["prose"][kind] += re.sub(r"\s", "", line[10:80]).upper()
            if kind and kind not in SKIP:
                got["lines"][kind].append(" ".join(line[6:].split()))
    except (ValueError, IndexError):
        return None
    return got if got["atoms"] else None


def place(a):
    return f"{a['chain']}:{a['residue']}{a['number']}:{a['name']}{a['alt'] and '/'+a['alt']}"


def resolution(p):
    """Resolution as stated in REMARK 2 and in the refinement record."""
    def first(number, pattern):
        found = [re.search(pattern, x) for x in p["remarks"].get(number, [])]
        return next((float(m.group(1)) for m in found if m), None)
    return first("2", r"RESOLUTION\.\s+([\d.]+)\s+ANG"), first("3", r"RESOLUTION RANGE HIGH \(ANGSTROMS\)\s*:\s*([\d.]+)")


def fractional(cell):
    a, b, c, *angles = cell
    ca, cb, cg = (math.cos(math.radians(x)) for x in angles)
    sg = math.sin(math.radians(angles[2]))
    v = math.sqrt(max(1-ca*ca-cb*cb-cg*cg+2*ca*cb*cg, 1e-12))
    return np.array([[1/a, -cg/(a*sg), (ca*cg-cb)/(a*v*sg)], [0, 1/(b*sg), (cb*cg-ca)/(b*v*sg)], [0, 0, sg/(c*v)]])


def sequence_faults(p):
    """Each unbroken run of residues must appear, in order, in the stated sequence."""
    out = []
    for chain, stated in p["seqres"].items():
        seen, runs = {}, []
        stop = max((e for e in p["ends"] if p["atoms"][e-1]["chain"] == chain), default=len(p["atoms"]))  # Ligands follow TER.
        for a in p["atoms"][:stop]:
            if a["chain"] == chain and a["name"] == "CA" and a["element"] != "CA":
                seen.setdefault(a["number"], set()).add(a["residue"])
        last = None
        for number, names in seen.items():
            n = int(re.match(r"-?\d+", number).group())
            if last is None or n not in (last, last+1):
                runs.append([])
            runs[-1].append((number, names))
            last = n
        start = 0
        for run in runs:
            fits = next((k for k in range(start, len(stated)-len(run)+1)
                         if all(stated[k+i] in names for i, (_, names) in enumerate(run))), None)
            if fits is None:
                best = max(range(max(len(stated)-len(run)+1, 1)), key=lambda k: sum(
                    k+i < len(stated) and stated[k+i] in names for i, (_, names) in enumerate(run)))
                wrong = [f"{chain}:{number} is {'/'.join(sorted(names))}" for i, (number, names) in enumerate(run)
                         if best+i >= len(stated) or stated[best+i] not in names]
                out += wrong[:3]
            else:
                start = fits+len(run)
    return out


def check(text):
    """Does the file agree with itself? Returns (codes, places, notes)."""
    p = parse(text)
    if p is None:
        return ["unreadable"], {}, {}
    found, notes = defaultdict(list), defaultdict(list)
    groups, by_serial = defaultdict(list), {a["serial"]: a for a in p["atoms"]}
    for a in p["atoms"]:
        groups[a["chain"], a["number"], a["residue"]].append(a)
        bare = re.sub(r"^\d+", "", a["name"]).upper()
        if a["element"] and not bare.startswith("H" if a["element"] == "D" and bare[:1] == "H" else a["element"]):
            found["element_name"].append(f"{place(a)} is {a['element']}")
        if not 0 <= a["occupancy"] <= 1:
            (notes["water_occupancy"] if a["residue"] == "HOH" else found["occupancy"]).append(f"{place(a)} {a['occupancy']:.2f}")
        elif a["occupancy"] == 0 and a["element"] not in ("H", "D"):
            notes["zero_occupancy"].append(place(a))
    for (chain, number, residue), atoms in groups.items():
        if len(atoms) == 1 and residue in IONS and atoms[0]["element"] not in ("", IONS[residue]):
            found["element_name"].append(f"{place(atoms[0])} is {atoms[0]['element']}")
        shares = defaultdict(float)
        for a in atoms:
            shares[a["name"]] += a["occupancy"]
        over = [n for n, v in shares.items() if v > 1.05]
        if over and len({a["alt"] for a in atoms}) > 1 and residue != "HOH":
            found["occupancy"].append(f"{chain}:{residue}{number} adds up to {shares[over[0]]:.2f}")
        heavy = [a for a in atoms if a["element"] not in ("H", "D")]
        for h in atoms:
            if h["element"] in ("H", "D"):
                near = [float(np.linalg.norm(h["xyz"]-a["xyz"])) for a in heavy if not h["alt"] or a["alt"] in ("", h["alt"])]
                if near and not 0.7 <= min(near) <= 1.45:
                    found["bond_length"].append(f"{place(h)} {min(near):.2f}")
    values = [a["b"] for a in p["atoms"]]
    if not 2 <= float(np.median(values)) <= 400:
        # Predicted models often store a confidence score or nothing here, so alone this is only worth a note.
        notes["b_scale"].append(f"typical value {float(np.median(values)):.2f}")
    found["sequence_record"] = sequence_faults(p) + [f"{c} states {n} residues and lists {len(p['seqres'][c])}"
                                                      for c, stated in p["counts"].items() for n in stated if n != len(p["seqres"][c])]
    found["disulfide_record"] = list(p["odd"])
    sulfur = {(a["chain"], a["number"]): a["xyz"] for a in reversed(p["atoms"]) if a["name"] == "SG"}
    for ends, same_copy, stated in p["disulfides"]:
        pair = sorted(ends)
        if same_copy and len(pair) == 2:
            gap = float(np.linalg.norm(sulfur[pair[0]]-sulfur[pair[1]])) if set(pair) <= sulfur.keys() else None
            if gap is None or gap > 3 or stated and abs(gap-stated) > 0.3:
                found["disulfide_record"].append(f"{pair[0][0]}:{pair[0][1]} to {pair[1][0]}:{pair[1][1]} "+(f"{gap:.1f}" if gap else "is not a cysteine pair"))
    for pair in p["bonds"]:
        ends = [by_serial.get(s) for s in sorted(pair)]
        if None in ends:
            notes["loose_bonds"].append(" to ".join(place(e) if e else "a missing atom" for e in ends))
        elif float(np.linalg.norm(ends[0]["xyz"]-ends[1]["xyz"])) > 3.6:
            found["bond_record"].append(" to ".join(place(e) for e in ends))
    if 0 < len(p["scale"]) < 3:
        found["cell_record"].append("part of the scale matrix is missing")
    if p["cell"] and len(p["scale"]) == 3 and min(p["cell"][:3]) > 2:
        gap = np.abs(fractional(p["cell"])-np.array([p["scale"][k] for k in "123"])).max()
        if not gap <= 0.0002:
            found["cell_record"].append("the unit cell and the scale matrix disagree")
    two, three = resolution(p)
    if two and three and abs(two-three) > 0.02:
        found["resolution_record"].append(f"stated as both {two:.2f} and {three:.2f}")
    near = crowded(p["atoms"])
    for a, b, d in near:
        both = a["residue"] == b["residue"] == "HOH"  # Two waters on one spot is untidy, not a broken structure.
        (notes["water_close"] if both else found["clash"]).append(f"{place(a)} {place(b)} {d:.2f}")
    return [k for k, v in found.items() if v], {k: v for k, v in found.items() if v}, {k: v for k, v in notes.items() if v}


def crowded(atoms):
    """Ligand or water atoms that sit on top of another residue, where both are fully present."""
    heavy = [a for a in atoms if a["element"] not in ("H", "D") and not a["alt"] and a["occupancy"] > 0.99]
    X, out = np.array([a["xyz"] for a in heavy]).reshape(-1, 3), []
    for i, a in enumerate(heavy):
        if a["het"]:
            for j in np.flatnonzero(np.linalg.norm(X-X[i], axis=1) < 1.15):
                b = heavy[j]
                if (a["chain"], a["number"]) != (b["chain"], b["number"]) and (not b["het"] or j > i):
                    out.append((a, b, float(np.linalg.norm(X[i]-X[j]))))
    return out


def table(p):
    """One key per atom. Alternative positions are ranked by occupancy, so their letters do not matter."""
    share, loose, order = defaultdict(float), defaultdict(float), {}
    for a in p["atoms"]:
        share[a["chain"], a["alt"]] += a["occupancy"]
        loose[a["chain"], a["alt"]] += a["b"]
        order.setdefault((a["chain"], a["alt"]), len(order))
    rank = lambda a: [(-round(share[k], 1), round(loose[k]), order[k]) for k in [(a["chain"], a["alt"])]]
    spots = defaultdict(list)
    for a in p["atoms"]:
        spots[a["chain"], a["number"], a["residue"], a["name"]].append(a)
    return {(*k, n): a for k, v in spots.items() for n, a in enumerate(sorted(v, key=rank))}


def lined_up(a, b):
    """Rename equivalent atoms in a, such as the two sides of a tyrosine ring, where that matches b."""
    def groups(t):
        out = defaultdict(dict)
        for (chain, number, residue, name, n), x in t.items():
            if residue in TWINS:
                out[chain, number, residue, n][name] = x["xyz"]
        return out
    mine, theirs, turn = groups(a), groups(b), {}
    for k, v in mine.items():
        # Ring atoms with alternatives may share one backbone position.
        whole = [mine.get((*k[:3], 0), {}) | v, theirs.get((*k[:3], 0), {}) | theirs.get(k, {})]
        turn[k] = swaps(k[2], *whole)
    return {(c, r, s, turn.get((c, r, s, n), {}).get(name, name), n): x for (c, r, s, name, n), x in a.items()}


def fresh(mine, theirs):
    """Findings that the original does not already have. Measured values at the end of a place are ignored."""
    bare = lambda x: re.sub(r" -?[\d.]+$", "", x)
    old = {k: {bare(x) for x in v} for k, v in theirs.items()}
    left = {k: [x for x in v if bare(x) not in old.get(k, ())] for k, v in mine.items()}
    return {k: v for k, v in left.items() if v}


def compare(text, original, limits):
    """Every atom and record against an original. Returns (codes, places, notes)."""
    p, q = parse(text), parse(original)
    if p is None or q is None:
        return ["unreadable"], {}, {}
    found, notes, a, b = defaultdict(list), defaultdict(list), table(p), table(q)
    a = lined_up(a, b)
    both = sorted(a.keys() & b.keys())
    light = lambda t: {k for k, v in t.items() if v["element"] in ("H", "D")}
    gone, extra = b.keys()-a.keys(), a.keys()-b.keys()
    for side, mine, words in ((gone, light(a), "removed"), (extra, light(b), "added")):
        if not mine and side & (light(a) | light(b)):  # All hydrogens stripped or added is a choice, not an error.
            side -= light(a) | light(b)
            notes["hydrogens"].append(words)
    found["atoms_missing"], found["atoms_added"] = ([place(t[k]) for k in sorted(s)] for s, t in ((gone, b), (extra, a)))
    if len(both) >= 3:
        gaps = fit(np.array([a[k]["xyz"] for k in both]), np.array([b[k]["xyz"] for k in both]))
        found["atom_moved"] = [f"{place(b[k])} {g:.2f}" for k, g in zip(both, gaps) if not g <= limits["atom_angstrom"]]
    def some(t):
        return any(v["spread"] is not None for v in t.values())
    for k in both:
        x, y = a[k], b[k]
        if x["element"] != y["element"] and x["element"] and y["element"]:
            found["element_name"].append(f"{place(y)} became {x['element']}")
        if abs(x["occupancy"]-y["occupancy"]) > limits["occupancy"]:
            found["occupancy"].append(f"{place(y)} {y['occupancy']:.2f} became {x['occupancy']:.2f}")
        if x["charge"] != y["charge"] and x["charge"] and y["charge"]:
            found["element_name"].append(f"{place(y)} charge {y['charge']} became {x['charge']}")
        if (x["spread"] is None) != (y["spread"] is None) and some(a) and some(b):
            found["b_factor"].append(f"{place(y)} directional part {'missing' if x['spread'] is None else 'added'}")
        if x["spread"] is not None and y["spread"] is not None and not np.abs(x["spread"]-y["spread"]).max() <= limits["spread"]:
            found["b_factor"].append(f"{place(y)} directional part")
        if abs(x["b"]-y["b"]) > limits["b_factor"]:
            found["b_factor"].append(f"{place(y)} {y['b']:.2f} became {x['b']:.2f}")
    records(p, q, a, b, found, notes)
    return [k for k, v in found.items() if v], {k: v for k, v in found.items() if v}, {k: v for k, v in notes.items() if v}


def records(p, q, a, b, found, notes):
    """Records both files have must agree. A whole kind of record left out is only noted."""
    def differ(name, mine, theirs, code):
        if mine and theirs and mine != theirs:
            found[code].append(name)
        elif bool(mine) != bool(theirs):
            notes["records"].append(f"{name} {'added' if mine else 'left out'}")
    differ("SEQRES", dict(p["seqres"]), dict(q["seqres"]), "sequence_record")
    differ("SSBOND", {e[0] for e in p["disulfides"]}, {e[0] for e in q["disulfides"]}, "disulfide_record")
    def bonds(f, t):
        k = {x["serial"]: key for key, x in t.items()}
        pairs = {frozenset(k.get(s, s) for s in pair) for pair in f["bonds"]}
        if notes["hydrogens"]:  # One file has no hydrogens, so their bonds cannot match.
            pairs = {p for p in pairs if not any(type(x) is not tuple or t[x]["element"] in ("H", "D") for x in p)}
        return pairs
    def stops(f):
        return {(x["chain"], x["number"]) for e in f["ends"] for x in [f["atoms"][e-1]] if x["residue"] != "HOH"}
    differ("TER", stops(p), stops(q), "record_changed")
    differ("CONECT", bonds(p, a), bonds(q, b), "bond_record")
    if p["cell"] and q["cell"] and max(abs(x-y) for x, y in zip(p["cell"], q["cell"])) > 0.011:
        found["cell_record"].append("unit cell")
    x, y = resolution(p), resolution(q)
    if any(i and j and abs(i-j) > 0.011 for i, j in zip(x, y)):
        found["resolution_record"].append("resolution")
    for name in sorted(p["prose"].keys() | q["prose"].keys()):
        differ(name, p["prose"].get(name), q["prose"].get(name), "record_changed")
    remarks = {f"REMARK {k}": (p["remarks"].get(k, []), q["remarks"].get(k, [])) for k in p["remarks"].keys() | q["remarks"].keys()}
    others = {k: (p["lines"].get(k, []), q["lines"].get(k, [])) for k in p["lines"].keys() | q["lines"].keys()}
    for name, (mine, theirs) in sorted((remarks | others).items()):
        mine, theirs = (Counter(re.sub(r"\s", "", x).upper() for x in side if x) for side in (mine, theirs))
        lost, new = list(theirs-mine), list(mine-theirs)
        # A whole section left out, or a remark added, is a choice. Part of a section changed is not.
        if mine and theirs and (lost or new and not name.startswith("REMARK")):
            found["record_changed"].append(f"{name}: {(new or lost)[0][:60]}")
        elif lost or new:
            notes["records"].append(f"{name} {'left out' if lost else 'added'}")


def check_packet(packet):
    """Both halves together: does it agree with itself, and with the original?"""
    first, _, _ = check(packet["model"])
    second, _, _ = compare(packet["model"], packet["original"], packet["limits"]) if packet["original"] else ([], {}, {})
    return sorted(set(first + second)), {}


def controls(packet):
    """Edits to the text of the file, one each."""
    lines = packet["original"].splitlines()
    def change(pick, edit, every=False):
        out, done = [], False
        for n in lines:
            hit = pick(n) and (every or not done)
            done = done or hit
            out.append(edit(n) if hit else n)
        if not done:
            raise ValueError("nothing to edit")
        return "\n".join(x for x in out if x is not None)+"\n"
    def put(start, text):
        return lambda n: n[:start]+text+n[start+len(text):]
    atom = lambda n: n.startswith("ATOM")
    water = lambda n: n.startswith("HETATM") and n[17:20] == "HOH"
    ca = next(n for n in lines if atom(n) and n[12:16] == " CA ")
    sequence = next(n for n in lines if n.startswith("SEQRES"))
    other = "TRP" if sequence[19:22] != "TRP" else "GLY"
    turned = []
    for n in lines:
        if n[:6] in ("ATOM  ", "HETATM"):
            x, y, z = (float(n[i:i+8]) for i in (30, 38, 46))
            n = n[:30]+f"{y+5:8.3f}{z-3:8.3f}{x+11:8.3f}"+n[54:]
        turned.append(n)
    relabel = lambda n: n[:16]+"BA"[n[16] == "B"]+n[17:]
    faults = [
        ("Water dropped onto an atom", change(water, lambda n: n[:30]+f"{float(ca[30:38])+.8:8.3f}"+ca[38:54]+n[54:]), "atom_moved+clash"),
        ("Water deleted", change(water, lambda n: None), "atoms_missing"),
        ("Element column wrong", change(atom, put(76, " C")), "element_name"),
        ("Occupancy set to zero", change(atom, put(54, "  0.00")), "occupancy"),
        ("B-factors on another scale", change(lambda n: n[:6] in ("ATOM  ", "HETATM"), lambda n: n[:60]+f"{float(n[60:66])/78.957:6.2f}"+n[66:], True),
         "b_factor"),
        ("Stated sequence has one wrong residue", change(lambda n: n == sequence, put(19, other)), "sequence_record"),
        ("Unit cell mistyped", change(lambda n: n.startswith("CRYST1"), lambda n: n[:6]+f"{float(n[6:15])+3:9.3f}"+n[15:]), "cell_record"),
        ("Resolution mistyped", change(lambda n: n.startswith("REMARK   2 RESOLUTION."), lambda n: n.replace("1.", "2.", 1)),
         "record_changed+resolution_record"),
        ("Helix moved along the chain", change(lambda n: n.startswith("HELIX"), put(21, "   2")), "record_changed"),
        ("Unreadable coordinate", change(atom, put(30, "   x.yyy")), "unreadable"),
        ("Turned and moved", "\n".join(turned)+"\n", "verified"),
        ("Atoms renumbered", change(lambda n: n[:6] in ("ATOM  ", "HETATM"), lambda n: n[:6]+f"{int(n[6:11])+5000:5d}"+n[11:], True)
         if not any(n.startswith("CONECT") for n in lines) else "\n".join(lines)+"\n\n", "verified"),
        ("Remarks left out", change(lambda n: n.startswith("REMARK"), lambda n: None, True), "verified")]
    if any(n.startswith("SSBOND") for n in lines):
        faults.append(("Disulfide given another partner", change(lambda n: n.startswith("SSBOND"), put(31, "  12")), "disulfide_record"))
    if any(atom(n) and n[16] in "AB" for n in lines):
        faults.append(("Alternative letters A and B exchanged", change(lambda n: n[:6] in ("ATOM  ", "HETATM", "ANISOU") and n[16] in "AB",
                                                                       relabel, True), "verified"))
    return [Control(name, ("model",), text, want) for name, text, want in faults]


def versions():
    return dict(numpy=np.__version__)


def run(packet, root):
    from pathlib import Path
    out = []
    for name in packet["entries"]:
        text = (Path(root)/f"fixtures/structures/{name}.pdb").read_text()
        p = dict(model=text, original=text, limits=packet["limits"])
        out.append(dict(name=name, **campaign(p, controls(p), check_packet)))
    return out
