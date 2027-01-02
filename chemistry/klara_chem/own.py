"""Check a file of your own. Molecules: .sdf .mol .smi .json. Proteins: .pdb .ent .cif. Add an original to compare with."""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from klara_chem.receipts import load

PROTEIN, MOLECULE = (".pdb", ".ent", ".cif"), (".sdf", ".mol", ".smi", ".json")
SAYS = dict(
    syntax="The SMILES cannot be read", valence="An atom has too many bonds", aromaticity="An aromatic ring is impossible",
    sanitize="The structure breaks a basic chemistry rule", sdf_damaged="The record is damaged or breaks a chemistry rule",
    order_dependence="The name changes when the atoms are listed in another order",
    identifier="The structure and the InChI or InChIKey describe different molecules",
    formula="The formula does not match the structure", mass="The mass does not match the structure",
    sdf_identity="The drawing shows a different molecule", sdf_fields="Data fields in the file belong to another molecule", bond_length="A bond is impossibly long or short",
    bond_angle="Two atoms around a corner are impossibly near or far", self_clash="The molecule runs into itself",
    flatness="A ring or double bond that must be flat is bent", unreadable="The file cannot be read",
    peptide_bond="The protein chain is broken between neighbours", clash="Atoms of different residues overlap",
    handedness="An amino acid has the wrong handedness or is squashed flat", element_name="An atom's name and element disagree",
    repeated_atom="An atom is listed twice", residue_mapping="Residue names or numbers differ from the original",
    rmsd="The backbone differs from the original", tm_score="The overall fold differs from the original",
    dockq="The chains fit together differently from the original", rmsd_methods="Two ways of measuring the backbone disagree",
    atoms_missing="Atoms in the original are missing", atoms_added="Atoms were added that the original lacks",
    atom_moved="Atoms have moved", different_molecule="Not the same molecule as the original",
    different_stereo="Same atoms and bonds as the original, but a different 3D arrangement",
    occupancy="Atoms are counted more than once, or not at all", b_factor="The B-factors differ from the original",
    sequence_record="The stated sequence does not match", disulfide_record="A listed disulfide does not match the atoms",
    bond_record="A listed bond does not match the atoms", cell_record="The unit cell does not match",
    resolution_record="The stated resolution does not match", record_changed="Header lines differ from the original",
    name="The name gives a different formula", unverified_open_shell="It has an odd number of electrons, which these checks do not cover", unverified_no_3d="It has no 3D positions, so its shape was not checked", unverified_element="It has an element the check does not cover",
    unverified_sdf_stereo="The drawing and the name do not give the same amount of 3D detail",
    unverified_model_count="The file holds more than one model. Split it and check one at a time",
    unverified_no_protein="No protein was found", unverified_backbone_missing="Some residues lack backbone atoms",
    unverified_modified_link="A modified amino acid is not linked in the usual way, so its links were not checked",
    unverified_alternative_link="Two neighbours are given in different arrangements, so their link was not checked",
    unverified_chain_gap="Residues are missing from the chain, so the gap itself was not checked",
    unverified_tm_score="The fold score could not be computed", unverified_usalign_missing="The fold scoring program is not installed",
    unverified_usalign_changed="The fold scoring program is not the reviewed build",
    unverified_dockq_no_interface="The chains do not touch, so their fit was not scored", unverified_crash="The check stopped with an error",
    unverified_count="The original holds a different number of molecules", unverified_empty="There was nothing to check",
    close="Atoms sit closer than usual. Real crystal structures often have a few",
    twisted="Twisted chain links. Rare, but real ones exist", cis="Cis chain links that do not involve proline. Rare, so worth checking",
    incomplete="Side chains with missing atoms. Common where a crystal was blurred", nonstandard="Modified amino acids, checked for bonds to neighbours only",
    others="Ligands, water or nucleic acid. Only compared with an original, never checked alone",
    b_scale="B-factors are off the usual scale. Predicted models often keep a confidence score there", loose_bonds="Listed bonds to atoms that are not in the file", water_close="Two waters in nearly the same place", water_occupancy="Water counted more than once. Older files often have a few", zero_occupancy="Atoms marked as not really seen", hydrogens="Hydrogens, compared with the original",
    records="Header sections, compared with the original", unread="Fields this tool does not know, so they were not checked",
    cif_part="Occupancies, B-factors, sequence and header records are checked in PDB files only", open_stereo="Centres whose handedness is not stated", drawn_flat="A flat drawing, so its 3D shape was not checked")
TAGS = {"PUBCHEM_IUPAC_INCHI": "inchi", "PUBCHEM_IUPAC_INCHIKEY": "inchikey", "PUBCHEM_MOLECULAR_FORMULA": "formula",
        "PUBCHEM_MONOISOTOPIC_WEIGHT": "mass", "PUBCHEM_SMILES": "smiles",
        "INCHI": "inchi", "INCHIKEY": "inchikey", "FORMULA": "formula", "SMILES": "smiles"}


def result(name, codes, places=None, notes=None, facts=None):
    from klara_chem.adapter import state
    codes = sorted(set(codes))
    places = places or {}
    say = lambda group: [dict(code=c, says=SAYS.get(c, c), where=places.get(c, [])) for c in group]
    return dict(name=name, verdict=state(codes), problems=say(c for c in codes if not c.startswith("unverified_")),
                not_checked=say(c for c in codes if c.startswith("unverified_")),
                notes=[dict(code=k, says=SAYS[k], where=v) for k, v in (notes or {}).items() if v], facts=facts or {})


def records(path):
    """Yields (name, claims, molecule block or None, fields we do not know)."""
    from rdkit import Chem
    kind, text = path.suffix.lower(), path.read_text(errors="replace")
    if kind == ".json":
        got = load(path)
        for n, row in enumerate(got if isinstance(got, list) else [got], 1):
            row = {k.lower(): v for k, v in row.items()}
            known = set(TAGS.values()) | {"name", "sdf", "cid"}
            yield (str(row.get("name", f"record {n}")), {k: str(v).strip() for k, v in row.items() if k in set(TAGS.values())},
                   row.get("sdf"), sorted(row.keys()-known))
    elif kind == ".smi":
        for n, line in enumerate(filter(str.strip, text.splitlines()), 1):
            smiles, _, name = line.strip().partition(" ")
            yield name.strip() or f"line {n}", dict(smiles=smiles), None, []
    else:
        for n, block in enumerate((b for b in re.split(r"^\$\$\$\$[ \t]*\n?", text.replace("\r\n", "\n"), flags=re.M) if b.strip()), 1):
            supplier = Chem.SDMolSupplier()
            supplier.SetData(block, sanitize=False, removeHs=False)
            raw = supplier[0] if len(supplier) else None
            props = raw.GetPropsAsDict() if raw is not None else {}
            claims = {TAGS[k.upper()]: str(v) for k, v in props.items() if k.upper() in TAGS}
            yield block.split("\n", 1)[0].strip() or f"record {n}", claims, block, []


def molecule(name, claims, block, unread=(), original=None):
    from rdkit import Chem
    from rdkit.Chem import Descriptors, inchi
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    from klara_chem import molecules as m, shape
    places, drawn = {}, None
    if block:
        drawn = Chem.MolFromMolBlock(block, removeHs=False)
        if drawn is None:
            return result(name, ["sdf_damaged"]), None
        if drawn.GetNumConformers() and drawn.GetConformer().Is3D():
            Chem.AssignStereochemistryFrom3D(drawn)
    mol, bad = m.parse(claims["smiles"]) if claims.get("smiles") else (Chem.RemoveHs(drawn) if drawn is not None else None, None)
    if bad:
        return result(name, [bad]), None
    if mol is None:
        return result(name, ["unverified_empty"]), None
    found = inchi.MolToInchi(mol)
    full = dict(name=name, smiles=claims.get("smiles") or Chem.MolToSmiles(mol), inchi=claims.get("inchi") or found,
                formula=claims.get("formula") or CalcMolFormula(mol), mass=claims.get("mass") or
                Descriptors.ExactMolWt(mol)+Chem.GetFormalCharge(mol)*m.ELECTRON)
    full["inchikey"] = claims.get("inchikey") or inchi.InchiToInchiKey(full["inchi"])
    codes, got = m.check(dict(molecules=[full], seed=1, tolerances=load(ROOT/"fixtures/molecules.json")["tolerances"],
                            sdf=dict(block=block, inchi=full["inchi"]) if block else None))
    places["sdf_fields"] = got["sdf_fields"]
    solid = bool(block) and drawn.GetNumConformers() and drawn.GetConformer().Is3D()
    if solid:
        more, where = shape.check(drawn)
        codes, places = codes+more, places | where
    if original is not None and inchi.MolToInchi(original) != found:
        codes.append("different_stereo" if m.flat(inchi.MolToInchi(original)) == m.flat(found) else "different_molecule")
    open_ = [f"{mol.GetAtomWithIdx(i).GetSymbol()}{i+1}" for i, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True) if tag == "?"]
    return result(name, codes, places, dict(unread=list(unread), open_stereo=open_, drawn_flat=["no 3D positions"]*(bool(block) and not solid)), dict(
        formula=CalcMolFormula(mol), mass_u=round(float(full["mass"]), 6) if "mass" not in codes else None, smiles=Chem.MolToSmiles(mol),
        inchi=found, compared_with_the_file=sorted(claims))), mol


def protein(path, original=None):
    """With an original, flaws that the original already has are not held against the file."""
    from klara_chem import pdbfile, structures as s
    limits, scores = load(ROOT/"fixtures/geometry.json")["limits"], load(ROOT/"fixtures/scores.json")
    model, bad = s.read(path)
    native, worse = s.read(original) if original else (None, None)
    if bad or worse:
        return result(path.name, [bad or worse])
    everything = lambda m: s.geometry(dict(model=m, limits=limits, known_contacts=[]))
    (codes, got), (before, had) = everything(model), everything(native) if native else ([], None)
    plain = path.suffix.lower() != ".cif"  # mmCIF gets the structure checks only.
    text = path.read_text(errors="replace") if plain else ""
    _, own, notes = pdbfile.check(text) if plain else ([], {}, {})
    places = dict(got["faults"]) | dict(peptide_bond=got["broken"]) | {k: got["faults"].get(k, [])+v for k, v in own.items()}
    notes = dict(got["notes"]) | notes
    unsure = sorted({c for c in codes if c.startswith("unverified_") and codes.count(c) > before.count(c)})
    if native:
        old = dict(had["faults"]) | dict(peptide_bond=had["broken"])
        if original.suffix.lower() != ".cif":
            theirs = original.read_text(errors="replace")
            old |= {k: old.get(k, [])+v for k, v in pdbfile.check(theirs)[1].items()}
        known = set(s.contacts(native, limits["overlap_angstrom"], limits["polar_overlap_angstrom"])[0])
        places = pdbfile.fresh(places, old)
        places["clash"] = places.get("clash", [])+[x for x in got["new_contacts"] if x not in known]
        need = ["rmsd", "tm_score"] + ["dockq"]*(len(native["chains"]) > 1)
        scored, every = s.score(dict(native=native, model=model, require=need, tolerances=scores["tolerances"],
                                     usalign_sha256=scores["usalign_sha256"]), ROOT)
        alone = scored == ["unverified_dockq_no_interface"]  # Chains that do not touch have no fit to score.
        places |= {c: [] for c in scored if not c.startswith("unverified_")}
        unsure += [] if alone else [c for c in scored if c.startswith("unverified_")]
        whole = every.get("every_atom", {})
        found = dict(atoms_missing=whole.get("missing", []), atoms_added=whole.get("added", []), atom_moved=whole.get("moved", []))
        if not found["atom_moved"] and not found["atoms_added"]:
            places.pop("clash")  # Nothing moved, so a contact can only have crossed the limit by rounding.
        if plain and original.suffix.lower() != ".cif":
            _, more, aside = pdbfile.compare(text, theirs, load(ROOT/"fixtures/records.json")["limits"])
            found = {k: [] for k in found} | more
            notes |= aside
            places = {k: v for k, v in places.items() if k not in ("atoms_missing", "atoms_added", "atom_moved")}
        places |= {k: places.get(k, [])+v for k, v in found.items() if v}
        codes = [k for k, v in places.items() if v or k in scored]
    else:
        # Alone, a few close contacts prove nothing. Atoms almost on top of each other do.
        notes["close"] = got["new_contacts"]
        places["clash"] = own.get("clash", [])+s.contacts(model, 1.2, 1.6)[0]
        codes = [k for k, v in places.items() if v]
    codes += unsure
    count = sum(len(c["residues"]) for c in model["chains"])
    notes["cif_part"] = ["not checked here"]*(not plain or bool(original) and original.suffix.lower() == ".cif")
    notes["others"] = [f"{sum(len(c['residues']) for c in model['other'])} groups"]*bool(model["other"])
    return result(path.name, codes, places, notes, dict(chains=[c["id"] for c in model["chains"]], residues=count,
                  compared_with_original=bool(native)))


def main(path, original=None):
    path, original = Path(path), Path(original) if original else None
    if path.suffix.lower() in PROTEIN:
        return [protein(path, original)]
    mine, references = list(records(path)), [None]
    if original:
        references = [molecule(*r)[1] for r in records(original)]
        if not references or None in references:
            return [result(original.name, ["unreadable"])]
    if len(references) not in (1, len(mine)):
        return [result(original.name, ["unverified_count"])]
    references *= len(mine) if len(references) == 1 else 1  # One original for all, or one each in the same order.
    return [molecule(*r, original=ref)[0] for r, ref in zip(mine, references)] or [result(path.name, ["unverified_empty"])]


if __name__ == "__main__":
    sys.stdout.write(json.dumps(main(*sys.argv[1:]), allow_nan=False)+"\n")
