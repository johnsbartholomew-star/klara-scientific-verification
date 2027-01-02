"""Small-molecule PySCF checks. Agreement between calculations, not experimental accuracy."""
import itertools
import math
from collections import Counter

import numpy as np
import pyscf
import scipy
from pyscf import cc, fci, gto, lib, scf

from .adapter import Control, campaign
from .receipts import atoms_in

WORDS = {"water": "H2O", "ammonia": "NH3", "methane": "CH4", "hydrogen": "H2", "nitrogen": "N2", "oxygen": "O2", "fluorine": "F2",
         "carbon monoxide": "CO", "carbon dioxide": "CO2", "hydrogen fluoride": "HF", "hydroxide": "OH-", "lithium hydride": "LiH",
         "beryllium hydride": "BeH2", "dilithium": "Li2", "helium hydride": "HeH+", "hydronium": "H3O+", "ammonium": "NH4+"}
BOHR = 0.529177210903  # angstrom, CODATA 2018


def versions():
    return dict(pyscf=pyscf.__version__, numpy=np.__version__, scipy=scipy.__version__)


def rotation(seed):
    """Proper rotation from a seeded unit quaternion."""
    q = np.random.default_rng(seed).normal(size=4)
    w, x, y, z = q/np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                     [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])


def build(elements, xyz, packet):
    return gto.M(atom=[(e, tuple(r)) for e, r in zip(elements, xyz)], unit="Bohr", basis=packet["basis"],
                 charge=packet["charge"], spin=0, symmetry=False, verbose=0, max_memory=1000)


def hartree_fock(elements, xyz, packet):
    mf = scf.RHF(build(elements, xyz, packet))
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-12, 1e-8, packet["max_cycle"]
    mf.kernel()
    return mf


def _boys(t):
    return 1 - t/3 if t < 1e-12 else 0.5 * math.sqrt(math.pi/t) * math.erf(math.sqrt(t))


def separate_rhf(mol):
    """Own integrals and own SCF for two electrons in two s functions. Shares only the basis table."""
    shells = []
    for i in range(mol.nbas):
        if mol.bas_angular(i) != 0 or mol.bas_nctr(i) != 1:
            return None
        ex, co = mol.bas_exp(i), mol._libcint_ctr_coeff(i)[:, 0]
        # Normalize the contraction here, from the analytic self-overlap.
        raw = co * 1.0
        norm = sum(a*b*(math.pi/(p+q))**1.5 for a, p in zip(raw, ex) for b, q in zip(raw, ex))
        shells.append((mol.bas_coord(i), ex, raw/math.sqrt(norm)))
    if mol.nelectron != 2 or len(shells) != 2:
        return None
    nuclei = [(mol.atom_charge(i), mol.atom_coord(i)) for i in range(mol.natm)]

    def pairs(i, j):
        (A, ea, ca), (B, eb, cb) = shells[i], shells[j]
        r2 = float(np.sum((A-B)**2))
        for a, x in zip(ea, ca):
            for b, y in zip(eb, cb):
                p = a+b
                yield a, b, p, (a*A+b*B)/p, x*y*math.exp(-a*b/p*r2), r2
    S, H = np.zeros((2, 2)), np.zeros((2, 2))
    for i, j in itertools.product(range(2), repeat=2):
        for a, b, p, P, k, r2 in pairs(i, j):
            s, m = k*(math.pi/p)**1.5, a*b/p
            S[i, j] += s
            H[i, j] += s*m*(3-2*m*r2)
            H[i, j] -= sum(z*k*2*math.pi/p*_boys(p*float(np.sum((P-R)**2))) for z, R in nuclei)
    G = np.zeros((2,)*4)
    for i, j, k, l in itertools.product(range(2), repeat=4):
        for _, _, p, P, x, _ in pairs(i, j):
            for _, _, q, Q, y, _ in pairs(k, l):
                t = p*q/(p+q)*float(np.sum((P-Q)**2))
                G[i, j, k, l] += x*y*2*math.pi**2.5/(p*q*math.sqrt(p+q))*_boys(t)
    w, v = np.linalg.eigh(S)
    X = v @ np.diag(w**-0.5) @ v.T
    D, last = np.zeros((2, 2)), None
    for _ in range(500):
        F = H + np.einsum("kl,ijkl->ij", D, G) - 0.5*np.einsum("kl,ikjl->ij", D, G)
        energy = 0.5*float(np.sum(D*(H+F)))
        if last is not None and abs(energy-last) < 1e-13:
            break
        last, c = energy, X @ np.linalg.eigh(X @ F @ X)[1][:, 0]
        D = 2*np.outer(c, c)
    else:
        return None
    (za, A), (zb, B) = nuclei
    return energy + za*zb/float(np.linalg.norm(A-B))


def check(packet):
    tol, codes, got = packet["tolerances"], [], {}
    elements = [a["element"] for a in packet["atoms"]]
    xyz = np.array([a["xyz_angstrom"] for a in packet["atoms"]], dtype=float) / BOHR
    claimed = np.array([a["gradient"] for a in packet["atoms"]], dtype=float)
    name = str(packet.get("name", "")).strip()
    stated = atoms_in(WORDS.get(name.lower(), name))  # A name such as "OH-" or "water" is a claim too.
    if stated and stated != (Counter(elements), packet["charge"]):
        codes.append("name")
    if (sum(gto.charge(e) for e in elements)-packet["charge"]) % 2:
        return codes + ["unverified_open_shell"], got  # These checks need paired electrons.
    lib.num_threads(1)
    mf = hartree_fock(elements, xyz, packet)
    if not mf.converged:
        return ["unverified_not_converged"], dict(converged=False)
    e = got["rhf_hartree"] = float(mf.e_tot)
    if not abs(e - packet["reference"]["rhf_hartree"]) <= tol["energy_hartree"]:
        codes.append("energy_reference")
    # Same molecule, moved, turned and listed backwards.
    turned = (xyz @ rotation(packet["seed"]).T + np.array([1.0, -2.0, 0.5]))[::-1]
    other = hartree_fock(elements[::-1], turned, packet)
    got["rotation_gap_hartree"] = abs(float(other.e_tot) - e)
    if not (other.converged and got["rotation_gap_hartree"] <= tol["energy_hartree"]):
        codes.append("invariance")
    # Analytic force against central differences, and against the supplied values.
    grad = mf.nuc_grad_method()
    grad.verbose = 0
    analytic, h, numeric = grad.kernel(), 1e-3, np.zeros_like(xyz)
    for i, k in itertools.product(range(len(xyz)), range(3)):
        pair = []
        for sign in (1, -1):
            moved = xyz.copy()
            moved[i, k] += sign*h
            step = hartree_fock(elements, moved, packet)
            if not step.converged:
                return ["unverified_not_converged"], got
            pair.append(float(step.e_tot))
        numeric[i, k] = (pair[0]-pair[1])/(2*h)
    got["gradient_gap"] = float(np.max(np.abs(analytic-numeric)))
    got["claimed_gradient_gap"] = float(np.max(np.abs(claimed-numeric)))
    if not got["gradient_gap"] <= tol["gradient_hartree_per_bohr"]:
        codes.append("gradient_method")
    if not got["claimed_gradient_gap"] <= tol["gradient_hartree_per_bohr"]:
        codes.append("gradient")
    solver = fci.FCI(mf)
    solver.conv_tol, solver.max_cycle = 1e-12, 200
    full = float(solver.kernel()[0])
    if not np.all(solver.converged):
        return codes + ["unverified_not_converged"], got
    got["fci_hartree"] = full
    if full > e + 1e-10:
        codes.append("fci_above_hf")
    if not abs(full - packet["reference"]["fci_hartree"]) <= tol["energy_hartree"]:
        codes.append("fci_reference")
    if mf.mol.nelectron == 2:
        coupled = cc.CCSD(mf)
        coupled.conv_tol, coupled.conv_tol_normt, coupled.max_cycle, coupled.verbose = 1e-12, 1e-9, 300, 0
        coupled.kernel()
        if not coupled.converged:
            codes.append("unverified_not_converged")
        got["ccsd_fci_gap_hartree"] = abs(float(coupled.e_tot) - full)
        if not got["ccsd_fci_gap_hartree"] <= tol["ccsd_fci_hartree"]:
            codes.append("ccsd_fci")
        own = separate_rhf(mf.mol)
        if own is not None:  # It covers two s functions only. Larger cases rely on the other comparisons.
            got["separate_rhf_gap_hartree"] = abs(own - e)
            if not got["separate_rhf_gap_hartree"] <= tol["energy_hartree"]:
                codes.append("separate_rhf")
    return codes, got


def turned_atoms(packet, seed):
    R = rotation(seed)
    return [dict(a, xyz_angstrom=(R @ np.array(a["xyz_angstrom"])).tolist(),
                 gradient=(R @ np.array(a["gradient"])).tolist()) for a in packet["atoms"]]


def controls(packet):
    first = packet["atoms"][-1]
    moved = [first["xyz_angstrom"][0], first["xyz_angstrom"][1], first["xyz_angstrom"][2] + 0.01]
    ref = packet["reference"]
    shifted = "energy_reference+fci_reference+gradient"
    faults = [
        ("Atom moved 0.01 angstrom", ("atoms", len(packet["atoms"])-1, "xyz_angstrom"), moved, shifted),
        ("Force sign flipped", ("atoms", len(packet["atoms"])-1, "gradient"),
         [-g for g in first["gradient"]], "gradient"),
        ("Named as another molecule", ("name",), "carbon dioxide", "name"),
        ("One electron too few", ("charge",), packet["charge"]+1, "name+unverified_open_shell" if atoms_in(
            WORDS.get(packet["name"], packet["name"])) else "unverified_open_shell"),
        ("Force missing", ("atoms", len(packet["atoms"])-1, "gradient"), ["nan"]*3, "gradient"),
        ("Energy changed by a millionth", ("reference", "rhf_hartree"), ref["rhf_hartree"]+1e-6, "energy_reference"),
        ("Correlation left out", ("reference", "fci_hartree"), ref["rhf_hartree"], "fci_reference"),
        ("Calculation stopped early", ("max_cycle",), 1, "unverified_not_converged"),
        ("Molecule rotated", ("atoms",), turned_atoms(packet, 99), "verified"),
        ("Atoms listed backwards", ("atoms",), packet["atoms"][::-1], "verified"),
    ]
    return [Control(*f) for f in faults]


def run(packet, _root):
    return [dict(name=p["name"], **campaign(q, controls(q), check)) for p in packet["molecules"]
            for q in [dict(p, tolerances=packet["tolerances"])]]
