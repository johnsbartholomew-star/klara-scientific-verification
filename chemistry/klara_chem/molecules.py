"""RDKit structure checks against published identifiers and a separate mass calculation."""
import random
import re
from fractions import Fraction

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors, inchi
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .adapter import Control, campaign

RDLogger.DisableLog("rdApp.*")
# Lightest-isotope masses in unified atomic mass units, NIST Atomic Weights and Isotopic Compositions.
MASS = {k: Fraction(v) for k, v in dict(
    H="1.00782503223", C="12", N="14.00307400443", O="15.99491461957", Na="22.9897692820",
    S="31.9720711744", Cl="34.968852682").items()}
SHUFFLES = 20


def versions():
    return dict(rdkit=rdBase.rdkitVersion, inchi=inchi.GetInchiVersion())


def parse(smiles):
    """Return (molecule, code). Parse, then ask RDKit which chemistry rule is broken."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None, "syntax"
    problems = {p.GetType() for p in Chem.DetectChemistryProblems(mol)}
    if problems & {"AtomValenceException"}:
        return None, "valence"
    if problems & {"KekulizeException", "AtomKekulizeException"}:
        return None, "aromaticity"
    if problems:
        return None, "sanitize"
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, None


def formula_mass(formula):
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if "".join(a + n for a, n in parts) != formula or any(a not in MASS for a, _ in parts):
        return None
    return float(sum(MASS[a] * int(n or 1) for a, n in parts))


def check(packet):
    codes, rows, rng = [], [], random.Random(packet["seed"])
    tol = packet["tolerances"]["mass_u"]
    for m in packet["molecules"]:
        mol, bad = parse(m["smiles"])
        if bad:
            codes.append(bad)
            continue
        name, names = Chem.MolToSmiles(mol), set()
        idents = {inchi.MolToInchi(mol)}
        for _ in range(SHUFFLES):
            order = list(range(mol.GetNumAtoms()))
            rng.shuffle(order)
            other = Chem.RenumberAtoms(mol, order)
            # Random output order, then a fresh parse, tests writing and reading as well as ranking.
            again = Chem.MolFromSmiles(Chem.MolToSmiles(other, canonical=False))
            names |= {Chem.MolToSmiles(other), Chem.MolToSmiles(again)}
            idents |= {inchi.MolToInchi(other), inchi.MolToInchi(again)}
        if names != {name} or len(idents) != 1:
            codes.append("order_dependence")
        if idents != {m["inchi"]} or inchi.InchiToInchiKey(m["inchi"]) != m["inchikey"]:
            codes.append("identifier")
        if CalcMolFormula(mol) != m["formula"]:
            codes.append("formula")
        separate = formula_mass(m["formula"])
        if separate is None:
            codes.append("unverified_element")
            continue
        gap = max(abs(separate - float(m["mass"])), abs(Descriptors.ExactMolWt(mol) - float(m["mass"])))
        if not gap <= tol:
            codes.append("mass")
        rows.append(dict(name=m["name"], smiles=name, mass_gap_u=gap))
    block = Chem.MolFromMolBlock(packet["sdf"]["block"], sanitize=True)
    if block is None:
        codes.append("sdf_damaged")
    elif inchi.MolToInchi(block) != packet["sdf"]["inchi"]:
        codes.append("sdf_identity")
    return codes, dict(molecules=rows, shuffles_each=SHUFFLES,
                       max_mass_gap_u=max((r["mass_gap_u"] for r in rows), default=None))


def controls(packet):
    at = {m["name"]: i for i, m in enumerate(packet["molecules"])}
    def edit(mol, field, value):
        return ("molecules", at[mol], field), value
    sdf = packet["sdf"]["block"]
    lines = sdf.split("\n")
    nitrogen = next(i for i, s in enumerate(lines[4:], 4) if s[31:34] == "N  ")
    swapped = list(lines)
    swapped[nitrogen] = swapped[nitrogen][:31] + "P  " + swapped[nitrogen][34:]
    faults = [
        ("Carbon with five bonds", *edit("cyclohexane", "smiles", "CC(C)(C)(C)C"), "valence"),
        ("Ring left open", *edit("cyclohexane", "smiles", "C1CCCCC"), "syntax"),
        ("Impossible aromatic ring", *edit("benzene", "smiles", "c1cccc1"), "aromaticity"),
        ("Wrong mirror image", *edit("L-alanine", "smiles", "C[C@H](C(=O)O)N"), "identifier"),
        ("Wrong double-bond side", *edit("cis-2-butene", "smiles", "C/C=C/C"), "identifier"),
        ("Stereochemistry dropped", *edit("L-tryptophan", "smiles", "C1=CC=C2C(=C1)C(=CN2)CC(C(=O)O)N"), "identifier"),
        ("Wrong published key", *edit("aspirin", "inchikey", packet["molecules"][at["caffeine"]]["inchikey"]), "identifier"),
        ("Wrong formula", *edit("ethanol", "formula", "C2H4O"), "formula+mass"),
        ("Mass off by 0.01", *edit("urea", "mass", "60.042362755"), "mass"),
        ("Element without a pinned mass", *edit("water", "formula", "H2Xe"), "formula+unverified_element"),
        ("SDF cut short", ("sdf", "block"), "\n".join(lines[:12]), "sdf_damaged"),
        ("SDF atom changed", ("sdf", "block"), "\n".join(swapped), "sdf_identity"),
        ("Same molecule written differently", *edit("ethanol", "smiles", "OCC"), "verified"),
        ("Aromatic notation", *edit("caffeine", "smiles", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"), "verified"),
        ("Molecule list reversed", ("molecules",), packet["molecules"][::-1], "verified"),
        ("Different shuffle seed", ("seed",), packet["seed"] + 1, "verified"),
    ]
    return [Control(*f) for f in faults]


def run(packet, _root):
    return [dict(name="molecules", **campaign(packet, controls(packet), check))]
