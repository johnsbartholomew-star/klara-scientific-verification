"""Runs inside one environment. Feeds one file to the unchanged checkers and prints the verdict."""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from klara_chem.adapter import state
from klara_chem.receipts import finite, load


def verdict(check):
    try:
        codes, measured = check()
    except Exception as e:  # A crash is never a pass.
        codes, measured = ["unverified_crash"], dict(error=f"{type(e).__name__}: {e}"[:300])
    if not finite(measured):  # Comparisons with NaN are always false, so they prove nothing.
        codes, measured = [*codes, "unverified_nonfinite"], dict(error="a measurement is not a finite number")
    return dict(verdict=state(codes), codes=sorted(set(codes)), measured=measured)


def molecule(path):
    m = load(path)
    from klara_chem import molecules
    p = load(ROOT/"fixtures/molecules.json")
    packet = dict(molecules=[dict({k: v for k, v in m.items() if k != "sdf"}, name="item")], seed=p["seed"],
                  tolerances=p["tolerances"], sdf=dict(block=m["sdf"], inchi=m["inchi"]))
    return molecules.check(packet)


def quantum(path):
    m = load(path)
    from klara_chem import quantum as q
    return q.check(dict(m, max_cycle=100, seed=7, tolerances=load(ROOT/"fixtures/quantum.json")["tolerances"]))


def structure(model_path, native_path, cif_path=None):
    from klara_chem import structures as s
    p, limits = load(ROOT/"fixtures/scores.json"), load(ROOT/"fixtures/geometry.json")["limits"]
    (native, bad), (model, code) = s.read(native_path), s.read(model_path)
    if bad or code:
        return [bad or code], {}
    if cif_path and s.read(cif_path) != (native, None):
        return ["format_disagreement"], {}
    need = ["rmsd", "tm_score"] + ["dockq"]*(len(native["chains"]) > 1)
    known = s.contacts(native, limits["overlap_angstrom"], limits["polar_overlap_angstrom"])[0]
    a, x = s.score(dict(native=native, model=model, require=need, tolerances=p["tolerances"],
                        usalign_sha256=p["usalign_sha256"]), ROOT)
    b, y = s.geometry(dict(model=model, limits=limits, known_contacts=known))
    return a+b, x | y


def make(name, charge, shape, by, path):
    """Reference numbers come from this same PySCF, so an untouched case tests repeatability and internal agreement."""
    import numpy as np
    from klara_chem import quantum as q
    atoms = [a.split() for a in shape.split(";")]
    el, xyz = [a[0] for a in atoms], np.array([[round(float(v)*float(by), 6) for v in a[1:]] for a in atoms])
    mf = q.hartree_fock(el, xyz/q.BOHR, dict(basis="sto-3g", charge=int(charge), max_cycle=100))
    g = mf.nuc_grad_method()
    g.verbose = 0
    solver = q.fci.FCI(mf)
    solver.conv_tol = 1e-12
    m = dict(name=name, charge=int(charge), basis="sto-3g",
             atoms=[dict(element=e, xyz_angstrom=x, gradient=d) for e, x, d in zip(el, xyz.tolist(), g.kernel().tolist())],
             reference=dict(rhf_hartree=float(mf.e_tot), fci_hartree=float(solver.kernel()[0])))
    Path(path).write_text(json.dumps(m, indent=1)+"\n")
    return [], dict(stretch=float(by))


if __name__ == "__main__":
    family, *args = sys.argv[1:]
    job = make if args[0] == "make" else dict(molecules=molecule, quantum=quantum, structures=structure)[family]
    sys.stdout.write(json.dumps(verdict(lambda: job(*args[args[0] == "make":])), sort_keys=True, allow_nan=False)+"\n")
