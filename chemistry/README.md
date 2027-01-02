# Klara chemistry and structure checks

Checks small molecules, small quantum chemistry calculations and protein structure files. Then it damages them on purpose and confirms each fault is caught for the right reason. CPU only. Tests run offline.

**Status:** version 0.2.1, an add-on to the [Scientific Verification Suite](../README.md). The first version **did not pass** its [blind test](blind/round-01/RESULT.md), catching 76 of 96 faults planted by others. Version 0.2.0 fixed what that showed and **passed** a [second blind test](blind/round-02/RESULT.md) on new files and new faults, catching 95 of 96 with no false alarms on 48 harmless changes. Proteins there were compared with a trusted original. Version 0.2.1 fixes the two mistakes that round found on untouched files. Nobody outside the project has reviewed it.

## Check your own file

```sh
bash bootstrap.sh                                                  # once, needs internet
python3 -B -m klara_chem inspect my-protein.pdb
python3 -B -m klara_chem inspect my-copy.pdb --original trusted.pdb
python3 -B -m klara_chem inspect my-molecules.sdf
```

Built and tested on Linux x86-64 with Python 3.12. Setup also needs git and g++. Run everything from this `chemistry` folder.

It reads `.pdb`, `.ent` and `.cif` for proteins, and `.sdf`, `.mol`, `.smi` and `.json` for molecules. Nothing is saved or sent. Add `--json` for a result that programs can read.

- **PASS:** these checks found nothing wrong. It does not mean the structure is right.
- **PROBLEM FOUND:** with the place, where there is one.
- **COULD NOT FULLY CHECK:** something was missing or unsupported.

A wrong but tidy file passes. Giving it a trusted original finds far more. [Real mistakes](real/README.md) shows both, and [similar work](SIMILAR.md) lists stronger tools for protein structures.

## Run the tests

```sh
python3 -B -m klara_chem freeze plans/NAME.json  # prints the plan digest
python3 -B -m klara_chem run plans/NAME.json DIGEST runs/NAME --trial
python3 -B -m klara_chem check runs/NAME
python3 -B -m klara_chem check records/run-01    # recheck the recorded run, no setup needed
python3 -B -m klara_chem compare runs/ONE runs/TWO
```

Leave out `--trial` only for an approved, recorded run. A run never overwrites an earlier one.

| Exit | Meaning |
|---|---|
| 0 | Every check passed |
| 1 | Something failed or is unverified. Read `status`. |
| 2 | The run could not start or a file could not be trusted |

## What is inside

| Part | Job |
|---|---|
| `klara_chem/receipts.py` | File hashes, receipts, `pass` / `fail` / `unverified` |
| `klara_chem/adapter.py` | Connects our checks to [klara-verify](../klara_verify/faults.py)'s fault injection, unchanged |
| `klara_chem/molecules.py` | RDKit identity, valence, formula, mass and SDF checks |
| `klara_chem/quantum.py` | PySCF energy and force checks, plus a small separate two-electron code |
| `klara_chem/shape.py` | 3D shape of small molecules, with PoseBusters' limits |
| `klara_chem/structures.py` | RMSD, TM-score, DockQ, chain links and clashes |
| `klara_chem/protein.py` | Bond lengths, handedness, and every atom against an original |
| `klara_chem/pdbfile.py` | The rest of a PDB file: occupancies, B-factors, sequence, header records |
| `klara_chem/own.py` | Checks for your own files, in plain words |
| `klara_chem/jobs.py` | File contract for a possible GPU worker. Design and local tests only. |
| `klara_chem/contract.py` | The 22 receipt and job scenarios |
| `blind/` | Blind tests, with faults planted by others |
| `real/` | Documented real mistakes and AI-made molecules |

There are two environments because DockQ needs NumPy below 2.0.

## What is ours and what is not

| Ours | Other people's |
|---|---|
| The planted faults and harmless edits, and the exact reason each must give | RDKit, PySCF, US-align, DockQ, Biopython and NumPy, which do most of the scientific calculation |
| The fault injection, from this suite | The molecule records (PubChem) and protein structures (wwPDB) |
| Receipts, the frozen-plan runner and the three-state verdicts | The published methods behind them, such as Kabsch superposition, TM-score, DockQ and Hartree-Fock, and PoseBusters' limits for 3D shapes |
| The code for the separate cross-checks: mass, two-electron energy, RMSD, bonds, handedness, clashes and file records | |
| The file contract for outside workers | |

Testing a checker with deliberate faults is an established idea. We claim this implementation, not the idea. See [similar work](SIMILAR.md).

## Good to know

- **TM-score pairs residues by number.** US-align's default finds its own best alignment, which can hide a residue mix-up.
- **US-align's complex mode pairs chains by their order in the file.** The same complex listed in the other order scored 0.14 instead of 1.00. The lab sorts chains first and keeps this case as a control.
- **Flaws the original already has are not held against a copy.** Real crystal structures contain some tight contacts and odd bonds.
- **mmCIF files get the structure checks only.** Their other records are not read.
- **Written chemical names are not checked.** A wrong IUPAC name in an SDF passes.
- **Receipts leave out machine names and paths.** Timings are kept separately in `finish.json`.
- **Commit numbers in `records/`** refer to the lab's original private repository. The files here were copied from it, and the plan's hashes still match them.
- **A US-align build from another compiler has a different hash.** The score test then reports `unverified` until the new build is reviewed and pinned.

## Tests of the lab itself

```sh
.venv-struct/bin/python -B -m unittest discover -s tests -v
.venv-chem/bin/python -B -m unittest discover -s tests -v
```

Each environment skips the modules it does not have. Some tests swap in a checker that accepts everything, or rejects everything, and require the lab to report failure.

## Licence

[MIT](LICENSE). Third-party tools and data keep their own terms, listed in [LICENSES.md](LICENSES.md).
