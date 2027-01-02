"""Rebuild the test packets from the pinned public files. Run once per environment: chem, struct."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
FIX = ROOT/"fixtures"


def put(name, value):
    (FIX/name).write_text(json.dumps(value, indent=1, sort_keys=True, ensure_ascii=True)+"\n")


def chem():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    import numpy as np
    from klara_chem import quantum as q
    mols = json.loads((FIX/"pubchem.json").read_text())
    caffeine = next(m for m in mols if m["name"] == "caffeine")
    m = Chem.MolFromSmiles(caffeine["smiles"])
    AllChem.Compute2DCoords(m)
    put("molecules.json", dict(molecules=mols, seed=20270101, tolerances=dict(mass_u=1e-5),
                               sdf=dict(block=Chem.MolToMolBlock(m), inchi=caffeine["inchi"])))
    half = np.radians(104.5/2)
    oh = 0.958
    # Rounded textbook bond lengths (NIST WebBook re for H2 and LiH). Stretched H2 is an arbitrary 1.5.
    cases = [("H2", 0, [("H", [0, 0, 0]), ("H", [0, 0, 0.741])]),
             ("H2 stretched", 0, [("H", [0, 0, 0]), ("H", [0, 0, 1.5])]),
             ("HeH+", 1, [("He", [0, 0, 0]), ("H", [0, 0, 0.774])]),
             ("LiH", 0, [("Li", [0, 0, 0]), ("H", [0, 0, 1.596])]),
             ("water", 0, [("O", [0, 0, 0]), ("H", [0, oh*float(np.sin(half)), oh*float(np.cos(half))]),
                           ("H", [0, -oh*float(np.sin(half)), oh*float(np.cos(half))])])]
    out = []
    for name, charge, atoms in cases:
        p = dict(name=name, charge=charge, basis="sto-3g", max_cycle=100, seed=7)
        el, xyz = [a for a, _ in atoms], np.array([x for _, x in atoms], dtype=float)/q.BOHR
        mf = q.hartree_fock(el, xyz, p)
        g = mf.nuc_grad_method()
        g.verbose = 0
        solver = q.fci.FCI(mf)
        solver.conv_tol = 1e-12
        p["atoms"] = [dict(element=e, xyz_angstrom=[float(v) for v in x], gradient=[float(v) for v in d])
                      for (e, x), d in zip(atoms, g.kernel())]
        p["reference"] = dict(rhf_hartree=float(mf.e_tot), fci_hartree=float(solver.kernel()[0]))
        out.append(p)
    put("quantum.json", dict(molecules=out, tolerances=dict(
        energy_hartree=1e-8, gradient_hartree_per_bohr=1e-5, ccsd_fci_hartree=1e-7)))


def struct():
    from klara_chem import structures as s
    from klara_chem.receipts import sha256
    lim = dict(peptide_min_angstrom=1.15, peptide_max_angstrom=1.6, overlap_angstrom=0.4, polar_overlap_angstrom=0.8,
               bond_angstrom=0.3, hand_volume=1.0, twist_degrees=30)
    entries, need = [], {"1ubq": ["rmsd", "tm_score"], "1ay7": ["rmsd", "tm_score", "dockq"]}
    for name in need:
        m, codes = s.load_entry(ROOT, name)
        assert not codes, (name, codes)
        found, _ = s.contacts(m, lim["overlap_angstrom"], lim["polar_overlap_angstrom"])
        entries.append(dict(id=name, known_contacts=found))
    put("geometry.json", dict(entries=entries, limits=lim))
    put("scores.json", dict(entries=[dict(id=k, require=v) for k, v in need.items()],
        usalign_sha256=sha256(ROOT/"build/bin/USalign"),
        tolerances=dict(rmsd_angstrom=0.01, atom_angstrom=0.02, tm_score=0.999, dockq=0.99, rmsd_methods_angstrom=0.01)))
    put("contract.json", dict(structure="fixtures/structures/1ubq.pdb"))


if __name__ == "__main__":
    dict(chem=chem, struct=struct)[sys.argv[1]]()
