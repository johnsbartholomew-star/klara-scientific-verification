"""RDKit structure checks against published identifiers and a separate mass calculation."""
import random
import re
from fractions import Fraction
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors, inchi
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .adapter import Control, campaign
from .receipts import atoms_in, load

RDLogger.DisableLog("rdApp.*")
# Mass of each element's most abundant isotope, from NIST. Separate from RDKit's own table.
MASS = {k: Fraction(v) for k, v in load(Path(__file__).resolve().parents[1]/"fixtures/masses.json")["mass"].items()}
ELECTRON = 0.000548579909  # u, CODATA. RDKit takes it off a cation's mass. PubChem counts atoms only.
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
    return Chem.RemoveHs(mol), None  # Written-out hydrogens are the same molecule.


def formula_mass(formula):
    found = atoms_in(formula)
    if found is None or any(a not in MASS for a in found[0]):
        return None
    return float(sum(MASS[a] * n for a, n in found[0].items()))


def flat(name):
    """An InChI without its stereo layers."""
    return "/".join(x for x in name.split("/") if x[:1] not in ("b", "t", "m", "s"))


def centres(mol):
    return sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())


def drawing(block, name, written=()):
    """Does an SDF show the molecule that the InChI names? Prefers a SMILES of the same molecule, which keeps its tautomer."""
    drawn = Chem.MolFromMolBlock(block, sanitize=True)
    if drawn is None:
        return ["sdf_damaged"]
    if inchi.MolToInchi(drawn) == name:
        return []
    same = [x for x in (parse(w)[0] for w in written) if x is not None and inchi.MolToInchi(x) == name]
    named = same[0] if same else inchi.MolFromInchi(name)
    if named is None or flat(inchi.MolToInchi(drawn)) != flat(name):
        return ["sdf_identity"]
    # A picture always shows one side of a double bond, even where the name leaves the side open.
    if drawn.HasSubstructMatch(named, useChirality=True) and centres(drawn) == centres(named):
        return []
    # No wedge where the name states a hand is a loss. A wedge that RDKit cannot read is only doubtful.
    wedged = {b.GetBeginAtomIdx() for b in drawn.GetBonds() if b.HasProp("_MolFileBondStereo") and b.GetProp("_MolFileBondStereo") in "16"}
    if centres(drawn) < centres(named) and len(wedged) < centres(named):
        return ["sdf_identity"]
    if named.HasSubstructMatch(drawn, useChirality=True) or drawn.HasSubstructMatch(named, useChirality=True):
        return ["unverified_sdf_stereo"]  # One says more than the other, without contradiction.
    return ["sdf_identity"]


def same(smiles, name, whole=True):
    """Does this SMILES describe the molecule that the InChI names? whole=False ignores 3D arrangement."""
    mol, bad = parse(smiles)
    found = None if bad else inchi.MolToInchi(mol)
    return bool(found) and (found == name or not whole and flat(found) == flat(name))


def fields(block, name):
    """Data fields after the drawing, in PubChem's naming, that do not fit the molecule. Written names are not checked."""
    mol = inchi.MolFromInchi(name)
    if mol is None:
        return []
    number = lambda v, want, by: abs(float(v)-want) <= by
    tests = dict(
        PUBCHEM_IUPAC_INCHI=lambda v: v == name, PUBCHEM_IUPAC_INCHIKEY=lambda v: v == inchi.InchiToInchiKey(name),
        PUBCHEM_SMILES=lambda v: same(v, name), PUBCHEM_CONNECTIVITY_SMILES=lambda v: same(v, name, False),
        PUBCHEM_MOLECULAR_FORMULA=lambda v: atoms_in(v) == atoms_in(CalcMolFormula(mol)),
        PUBCHEM_MOLECULAR_WEIGHT=lambda v: number(v, Descriptors.MolWt(mol), max(0.06, 2e-4*Descriptors.MolWt(mol))),
        PUBCHEM_MONOISOTOPIC_WEIGHT=lambda v: number(v, Descriptors.ExactMolWt(mol)+Chem.GetFormalCharge(mol)*ELECTRON, 0.001),
        # The likeliest isotope mix can differ from the lightest one if there is, say, bromine.
        PUBCHEM_EXACT_MASS=lambda v: not {a.GetSymbol() for a in mol.GetAtoms()} <= set("HCNOFPSI") or number(v, Descriptors.ExactMolWt(mol)+Chem.GetFormalCharge(mol)*ELECTRON, 0.001),
        PUBCHEM_TOTAL_CHARGE=lambda v: int(v) == Chem.GetFormalCharge(mol),
        PUBCHEM_HEAVY_ATOM_COUNT=lambda v: int(v) == mol.GetNumHeavyAtoms(),
        PUBCHEM_COMPONENT_COUNT=lambda v: int(v) == len(Chem.GetMolFrags(mol)),
        PUBCHEM_ISOTOPIC_ATOM_COUNT=lambda v: int(v) == sum(a.GetIsotope() > 0 for a in mol.GetAtoms()),
        PUBCHEM_ATOM_DEF_STEREO_COUNT=lambda v: int(v) == len(Chem.FindMolChiralCenters(mol)),
        PUBCHEM_COMPOUND_CID=lambda v: not block.split("\n", 1)[0].strip().isdigit() or v == block.split("\n", 1)[0].strip())
    out = []
    for key, value in re.findall(r"^> *<([^>]+)>[^\n]*\n([^\n]*)", block, re.M):
        if key in tests:
            try:
                fine = tests[key](value.strip())
            except ValueError:
                fine = False
            out += [] if fine else [key]
    return out


def check(packet):
    codes, rows, rng = [], [], random.Random(packet["seed"])
    tol = packet["tolerances"]["mass_u"]
    for m in packet["molecules"]:
        m = {k: v.strip() if isinstance(v, str) else v for k, v in m.items()}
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
        if atoms_in(CalcMolFormula(mol)) != atoms_in(m["formula"]):
            codes.append("formula")
        separate = formula_mass(m["formula"])
        if separate is None:
            codes.append("unverified_element")
            continue
        electrons = Chem.GetFormalCharge(mol)*ELECTRON
        ours, rdkit, claimed = separate, Descriptors.ExactMolWt(mol)+electrons, float(m["mass"])
        # Both conventions for an ion are in use, so either is accepted.
        gap = min(max(abs(ours-e-claimed), abs(rdkit-e-claimed)) for e in (0, electrons))
        # Mass tables differ slightly for heavy elements. Measured on the drawn atoms, so a wrong formula cannot widen it.
        if not gap <= tol + abs((formula_mass(CalcMolFormula(mol)) or rdkit)-rdkit):
            codes.append("mass")
        rows.append(dict(name=m["name"], smiles=name, mass_gap_u=gap))
    if packet["sdf"]:
        packet = dict(packet, sdf=dict(packet["sdf"], inchi=packet["sdf"]["inchi"].strip()))
        codes += drawing(packet["sdf"]["block"], packet["sdf"]["inchi"], [m["smiles"] for m in packet["molecules"]])
        odd = fields(packet["sdf"]["block"], packet["sdf"]["inchi"])
        codes += ["sdf_fields"]*bool(odd)
    return codes, dict(molecules=rows, shuffles_each=SHUFFLES,
                       sdf_fields=odd if packet["sdf"] else [], max_mass_gap_u=max((r["mass_gap_u"] for r in rows), default=None))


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
        ("Element without a pinned mass", *edit("water", "formula", "H2Tc"), "formula+unverified_element"),
        ("SDF cut short", ("sdf", "block"), "\n".join(lines[:12]), "sdf_damaged"),
        ("SDF field from another molecule", ("sdf", "block"), sdf+"> <PUBCHEM_MOLECULAR_WEIGHT>\n180.16\n\n", "sdf_fields"),
        ("SDF field that fits", ("sdf", "block"), sdf+"> <PUBCHEM_MOLECULAR_WEIGHT>\n194.19\n\n", "verified"),
        ("SDF atom changed", ("sdf", "block"), "\n".join(swapped), "sdf_identity"),
        ("Same molecule written differently", *edit("ethanol", "smiles", "OCC"), "verified"),
        ("Aromatic notation", *edit("caffeine", "smiles", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"), "verified"),
        ("Hydrogens written out", *edit("ethanol", "smiles", "[H]OC([H])([H])C([H])([H])[H]"), "verified"),
        ("Formula in another order", *edit("caffeine", "formula", "N4O2C8H10"), "verified"),
        ("Molecule list reversed", ("molecules",), packet["molecules"][::-1], "verified"),
        ("Different shuffle seed", ("seed",), packet["seed"] + 1, "verified"),
    ]
    return [Control(*f) for f in faults]


def run(packet, _root):
    return [dict(name="molecules", **campaign(packet, controls(packet), check))]
