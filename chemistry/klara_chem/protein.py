"""What a protein structure must look like on its own, and a full atom-by-atom comparison with an original."""
import math
from pathlib import Path

import numpy as np

from .receipts import load

TYPICAL = load(Path(__file__).resolve().parents[1]/"fixtures/residues.json")["typical"]

AROMATIC = "CB-CG CG-CD1 CG-CD2 CD1-CE1 CD2-CE2 CE1-CZ CE2-CZ"
SIDE = {k: [tuple(b.split("-")) for b in v.split()] for k, v in dict(
    ALA="", GLY="", ARG="CB-CG CG-CD CD-NE NE-CZ CZ-NH1 CZ-NH2", ASN="CB-CG CG-OD1 CG-ND2", ASP="CB-CG CG-OD1 CG-OD2",
    CYS="CB-SG", GLN="CB-CG CG-CD CD-OE1 CD-NE2", GLU="CB-CG CG-CD CD-OE1 CD-OE2",
    HIS="CB-CG CG-ND1 CG-CD2 ND1-CE1 CE1-NE2 NE2-CD2", ILE="CB-CG1 CB-CG2 CG1-CD1", LEU="CB-CG CG-CD1 CG-CD2",
    LYS="CB-CG CG-CD CD-CE CE-NZ", MET="CB-CG CG-SD SD-CE", PHE=AROMATIC, PRO="CB-CG CG-CD CD-N", SER="CB-OG",
    THR="CB-OG1 CB-CG2", TRP="CB-CG CG-CD1 CG-CD2 CD1-NE1 NE1-CE2 CE2-CD2 CD2-CE3 CE3-CZ3 CZ3-CH2 CH2-CZ2 CZ2-CE2",
    TYR=AROMATIC+" CZ-OH", VAL="CB-CG1 CB-CG2").items()}
MAIN = [("N", "CA"), ("CA", "C"), ("C", "O"), ("C", "OXT"), ("CA", "CB")]
# Centre, then three neighbours. The signed volume is positive in every natural L amino acid.
HANDS = {"ILE": ("CB", "CA", "CG1", "CG2"), "THR": ("CB", "CA", "OG1", "CG2")}


def expected(name):
    """Heavy atoms a complete residue has. OXT appears only at a chain end."""
    return {"N", "CA", "C", "O"} | ({"CB"} if name != "GLY" else set()) | {a for b in SIDE[name] for a in b}


def volume(at, centre, a, b, c):
    p = at[centre]
    return float(np.dot(at[a]-p, np.cross(at[b]-p, at[c]-p)))


def torsion(a, b, c, d):
    u, v, w = b-a, c-b, d-c
    return math.degrees(math.atan2(np.linalg.norm(v)*np.dot(u, np.cross(v, w)), np.dot(np.cross(u, v), np.cross(v, w))))


def measure(s):
    """Every measurement of every standard residue, with a readable place name."""
    out = dict(bonds=[], hands=[], twists=[], elements=[], repeated=[], incomplete=[], nonstandard=[])
    for c in s["chains"]:
        before = None
        for r in c["residues"]:
            place = f"{c['id']}:{r['name']}{r['number']}{r['insertion']}"
            at = {a[0]: np.array(a[2:], dtype=float)/1000 for a in r["atoms"]}
            if len(at) != len(r["atoms"]):
                out["repeated"].append(place)
            if r["name"] not in SIDE:
                out["nonstandard"].append(place)
            else:
                out["elements"] += [f"{place}:{a[0]}" for a in r["atoms"] if a[1] != a[0].lstrip("0123456789")[:1]]
                if expected(r["name"]) - at.keys():
                    out["incomplete"].append(place+" lacks "+" ".join(sorted(expected(r["name"])-at.keys())))
                out["bonds"] += [(f"{place}:{i}-{j}", float(np.linalg.norm(at[i]-at[j])), TYPICAL[group][f"{i}-{j}"])
                                 for group, bonds in (("*", MAIN), (r["name"], SIDE[r["name"]])) for i, j in bonds
                                 if i in at and j in at]
                for hand in [("CA", "N", "C", "CB")]*(r["name"] != "GLY") + [h for n, h in HANDS.items() if n == r["name"]]:
                    if set(hand) <= at.keys():
                        out["hands"].append((f"{place}:{hand[0]}", volume(at, *hand)))
            if before and {"CA", "C"} <= before.keys() and {"N", "CA"} <= at.keys() and np.linalg.norm(before["C"]-at["N"]) < 2:
                turn = abs(torsion(before["CA"], before["C"], at["N"], at["CA"]))
                out["twists"].append((place, min(turn, 180-turn), turn < 90))
            before = at
    return out


def sound(s, limits):
    """Faults that no correct structure shows, and notes on things worth a look. Needs no original."""
    m = measure(s)
    faults = dict(
        bond_length=[f"{p} {d:.2f}" for p, d, usual in m["bonds"] if not abs(d-usual) <= limits["bond_angstrom"]],
        handedness=[p for p, v in m["hands"] if not v >= limits["hand_volume"]],
        element_name=m["elements"], repeated_atom=m["repeated"])
    notes = dict(
        twisted=[f"{p} {t:.0f}" for p, t, _ in m["twists"] if t > limits["twist_degrees"]],
        cis=[p for p, t, cis in m["twists"] if cis and t <= limits["twist_degrees"] and ":PRO" not in p],
        incomplete=m["incomplete"], nonstandard=m["nonstandard"])
    return {k: v for k, v in faults.items() if v}, {k: v for k, v in notes.items() if v}


def fit(P, Q):
    """Distance of every point from its partner after the best overall fit. Points that moved are left out of the fit."""
    keep = np.ones(len(P), bool)
    for _ in range(5):
        p, q = P[keep].mean(0), Q[keep].mean(0)
        u, _, vt = np.linalg.svd((P[keep]-p).T @ (Q[keep]-q))
        u[:, -1] *= np.sign(np.linalg.det(u @ vt))
        gap = np.linalg.norm((P-p) @ (u @ vt) - (Q-q), axis=1)
        closest = gap <= max(np.median(gap)*3, 0.02)
        if (closest == keep).all() or closest.sum() < 3:
            break
        keep = closest
    return gap


# Pairs of atoms that only differ in name. Swapping both pairs of a ring together changes nothing.
RING, TWINS = (("CD1", "CD2"), ("CE1", "CE2")), dict(ASP=(("OD1", "OD2"),), GLU=(("OE1", "OE2"),), ARG=(("NH1", "NH2"),))
TWINS |= dict(PHE=RING, TYR=RING)


def swaps(residue, mine, theirs):
    """Names to exchange so that equivalent atoms line up. Uses distances inside the residue, so position does not matter."""
    pairs = TWINS.get(residue, ())
    need = {n for p in pairs for n in p} | {"N", "C"}
    if not pairs or not need <= mine.keys() & theirs.keys():
        return {}
    far = lambda t, n: np.array([np.linalg.norm(t[n]-t[k]) for k in ("N", "C")])
    gap = lambda order: max(np.abs(far(mine, x)-far(theirs, y)).max() for p in pairs for x, y in zip(p, p[::order]))
    if not gap(-1) < 0.05 < gap(1):
        return {}
    turn = {x: y for p in pairs for x, y in zip(p, p[::-1])}
    return turn | {"H"+x[1:]+n: "H"+y[1:]+n for x, y in turn.items() for n in ("", "1", "2")}  # Their hydrogens go along.


def compare(model, native):
    """Atom by atom after the best overall fit. Returns what is missing, added, renamed or moved."""
    def table(s, turn):
        return {(*k, turn.get(k, {}).get(a[0], a[0]), a[1]): np.array(a[2:], dtype=float)/1000 for k, r in residues(s).items() for a in r}
    def residues(s):
        return {(c["id"], r["number"], r["insertion"], r["name"]): r["atoms"] for c in s["chains"]+s.get("other", []) for r in c["residues"]}
    spots = [{k: {a[0]: np.array(a[2:], dtype=float)/1000 for a in r} for k, r in residues(s).items() if k[3] in TWINS} for s in (model, native)]
    a, b = table(model, {k: swaps(k[3], v, spots[1][k]) for k, v in spots[0].items() if k in spots[1]}), table(native, {})
    both = sorted(a.keys() & b.keys())
    gone, extra = (sorted(f"{k[0]}:{k[3]}{k[1]}{k[2]}:{k[4]}" for k in x) for x in (b.keys()-a.keys(), a.keys()-b.keys()))
    if len(both) < 3:
        return dict(missing=gone, added=extra, moved=[], largest_move=None)
    gap = fit(np.array([a[k] for k in both]), np.array([b[k] for k in both]))
    return dict(missing=gone, added=extra, largest_move=float(gap.max()),
                moved=[(f"{k[0]}:{k[3]}{k[1]}{k[2]}:{k[4]}", float(g)) for k, g in zip(both, gap)])
