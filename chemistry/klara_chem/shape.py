"""Is the 3D shape of a small molecule physically possible? It needs no original to compare with.

The idea and every limit come from PoseBusters (Buttenschoen, Morris and Deane, Chem. Sci. 2024, 15, 3130).
This is our own code, compared with PoseBusters' published verdicts in real/.
"""
import numpy as np
import rdkit
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from rdkit.Geometry import Point3D

from .adapter import Control, campaign

STRETCH, CLASH, FLAT = 0.25, 0.30, 0.25  # share of the limit, share of the limit, angstrom
RINGS = [Chem.MolFromSmarts(s) for s in ("a1aaaa1", "a1aaaaa1")]
DOUBLE = Chem.MolFromSmarts("[C;X3;^2](*)(*)=[C;X3;^2](*)(*)")


def off_plane(xyz):
    """Largest distance from the best flat plane through the points."""
    p = xyz-xyz.mean(0)
    return float(np.abs(p @ np.linalg.svd(p)[2][2]).max())


def check(mol):
    """Returns (codes, places). The molecule must have been sanitized."""
    if not mol.GetNumConformers() or not mol.GetConformer().Is3D() or not np.ptp(mol.GetConformer().GetPositions()[:, 2]):
        return ["unverified_no_3d"], {}
    whole = Chem.AddHs(mol, addCoords=True)
    limits = rdDistGeom.GetMoleculeBoundsMatrix(whole, scaleVDW=True)
    xyz, steps = whole.GetConformer().GetPositions(), Chem.GetDistanceMatrix(whole)
    heavy = [a.GetIdx() for a in whole.GetAtoms() if a.GetAtomicNum() > 1]
    found = dict(bond_length=[], bond_angle=[], self_clash=[], flatness=[])
    def name(*atoms):
        return "-".join(f"{whole.GetAtomWithIdx(int(i)).GetSymbol()}{i+1}" for i in atoms)
    for n, i in enumerate(heavy):
        for j in heavy[n+1:]:
            d, high, low = float(np.linalg.norm(xyz[i]-xyz[j])), limits[i, j], limits[j, i]
            if steps[i, j] <= 2:
                if not low*(1-STRETCH) <= d <= high*(1+STRETCH):
                    found["bond_length" if steps[i, j] == 1 else "bond_angle"].append(f"{name(i, j)} {d:.2f}")
            elif not d >= low*(1-CLASH):
                found["self_clash"].append(f"{name(i, j)} {d:.2f}")
    for b in mol.GetBonds():  # Hydrogens that the file itself places.
        i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        if "H" in (b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()):
            d = float(np.linalg.norm(xyz[i]-xyz[j]))
            if not limits[j, i]*(1-STRETCH) <= d <= limits[i, j]*(1+STRETCH):
                found["bond_length"].append(f"{name(i, j)} {d:.2f}")
    for pattern in [*RINGS, DOUBLE]:
        for atoms in mol.GetSubstructMatches(pattern):  # Only atoms the file itself places.
            if not off_plane(xyz[list(atoms)]) <= FLAT:
                found["flatness"].append(name(*atoms))
    return [k for k, v in found.items() if v], {k: v for k, v in found.items() if v}


def check_block(packet):
    mol = Chem.MolFromMolBlock(packet["sdf"], removeHs=False)
    return (["sdf_damaged"], {}) if mol is None else check(mol)


def controls(packet):
    def edit(change):
        mol = Chem.MolFromMolBlock(packet["sdf"], removeHs=False)
        xyz = mol.GetConformer().GetPositions()
        for i, p in enumerate(change(xyz.copy(), mol)):
            mol.GetConformer().SetAtomPosition(i, Point3D(*map(float, p)))
        return Chem.MolToMolBlock(mol)
    def stretch(xyz, mol):
        """Pull one end atom out to twice its bond length, hydrogens included."""
        a = next(a for a in mol.GetAtoms() if a.GetSymbol() != "H" and sum(n.GetSymbol() != "H" for n in a.GetNeighbors()) == 1)
        b = next(n for n in a.GetNeighbors() if n.GetSymbol() != "H")
        for i in [a.GetIdx()] + [n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "H"]:
            xyz[i] += xyz[a.GetIdx()]-xyz[b.GetIdx()] if i != a.GetIdx() else 0
        xyz[a.GetIdx()] += xyz[a.GetIdx()]-xyz[b.GetIdx()]
        return xyz
    def turn(xyz, _):
        return xyz @ np.array([[0., 1, 0], [0, 0, 1], [1, 0, 0]]) + [5, -3, 11]
    return [
        Control("End atom pulled to twice its bond length", ("sdf",), edit(stretch), "bond_angle+bond_length"),
        Control("Everything shrunk by half", ("sdf",), edit(lambda x, m: x/2), "bond_angle+bond_length+self_clash"
                if Chem.GetDistanceMatrix(Chem.MolFromMolBlock(packet["sdf"])).max() > 2 else "bond_angle+bond_length"),
        Control("Flattened to a drawing", ("sdf",), edit(lambda x, m: x*[1, 1, 0]), "unverified_no_3d"),
        Control("Turned and moved", ("sdf",), edit(turn), "verified"),
        Control("Mirror image has the same bond lengths", ("sdf",), edit(lambda x, m: x*[1, 1, -1]), "verified")]


def versions():
    return dict(rdkit=rdkit.__version__)


def run(packet, _root):
    return [dict(name=m["name"], **campaign(m, controls(m), check_block)) for m in packet["molecules"]]
