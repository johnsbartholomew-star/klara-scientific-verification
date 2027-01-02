# Third-party software and data

None of these are copied into this repository, except `klara-verify` and the data files listed last.

| Item | Version | Licence |
|---|---|---|
| RDKit | 2026.9.3 | BSD-3-Clause |
| InChI (inside RDKit) | 1.07.3 | MIT |
| PySCF | 2.15.1 | Apache-2.0 |
| NumPy, SciPy, h5py | see `locks/` | BSD-3-Clause, with bundled components under their own terms |
| Pillow | 13.0.0 | MIT-CMU |
| Biopython | 1.89 | Biopython License Agreement (permissive, notices must be kept) |
| DockQ | 2.1.3 | MIT |
| US-align | 20260527 | Permissive, notices and references must be kept |
| klara-verify | 0.1.1, in `vendor/` | MIT |
| 1UBQ, 1AY7, the protein files in `blind/`, and bond lengths measured from the files named in `fixtures/residues.json` | wwPDB archive | CC0 1.0 |
| `fixtures/masses.json` | NIST Atomic Weights and Isotopic Compositions | US government data, credit requested |
| AI-made molecules and verdicts used by `real/run.py`, not copied here | Zenodo record 24913687 | CC BY 4.0 |
| Limits in `klara_chem/shape.py` | PoseBusters, Chem. Sci. 2024, 15, 3130 | Numbers from the paper. None of its code is used. |
| `fixtures/pubchem.json`, the same records in `fixtures/molecules.json`, `fixtures/shapes.json`, `real/cases.json` and the molecule files in `blind/` | PubChem, retrieved 2027-01-01 and 2027-01-02 | NCBI places no restrictions on use or distribution, and asks for acknowledgment. See below. |

This lab's own code is under the [MIT License](LICENSE). That does not change the terms of anything listed above.

PubChem: data courtesy of the U.S. National Library of Medicine. [NCBI's policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) also says contributors may hold rights in material they submitted, and NCBI cannot clear those. We use common names and identifiers, formulas and masses only, and no contributor text, images or assay data.

US-align: C. Zhang, L. Freddolino, Y. Zhang (2026) Nat Protoc 21, 517-541. C. Zhang, M. Shine, A. M. Pyle, Y. Zhang (2022) Nat Methods 19, 1109-1115. C. Zhang, A. M. Pyle (2022) iScience 25, 105218.
