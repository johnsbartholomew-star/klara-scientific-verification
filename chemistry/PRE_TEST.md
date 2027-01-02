# Pre-test plan · frozen 2027-01-02 for recorded run 01

**Question:** does this lab accept correct chemistry and protein-structure files, and reject damaged ones for the right reason?

**Scope:** software checks on public data and synthetic faults. No new chemistry, no protein folding, no GPU, no paid service, no private study data. A pass does not show speed, experimental accuracy, or that a molecule is safe, useful or can be made.

| Test | Must hold on the originals |
|---|---|
| molecules | 32 PubChem molecules: one SMILES and one InChI over 20 atom orders each; InChI, InChIKey and formula equal PubChem; mass within 1e-5 u of PubChem by RDKit and by a separate sum |
| quantum | H2, stretched H2, HeH+, LiH, water in STO-3G: energy unchanged by rotation, shift and atom order within 1e-8 hartree; analytic force within 1e-5 hartree/bohr of central differences; full CI not above Hartree-Fock. Two-electron cases: CCSD equals full CI within 1e-7 hartree, and a separate integral and SCF code equals PySCF within 1e-8 hartree |
| scores | 1UBQ and 1AY7: PDB and mmCIF agree exactly; RMSD at most 0.001 angstrom, TM-score at least 0.999, DockQ at least 0.99 for 1AY7 |
| geometry | Peptide bonds 1.15 to 1.60 angstrom; no contact beyond those in the original file. Overlap limits 0.4 angstrom, or 0.8 between N and O atoms |
| contract | Each of 22 receipt and job scenarios ends exactly as listed |

**Controls:** every planted fault must be rejected with its exact listed codes. Every harmless edit must be accepted. One miss, one false rejection or one different code fails the test.

**States:** `pass`, `fail`, `unverified`. A missing tool, crash, unconverged calculation or unsupported check is `unverified`.

**Resources:** no time, memory or CPU caps, by the owner's choice. Each calculation uses one thread so that repeated runs match.

**Rules:** one recorded run of the frozen plan. No tolerance changes after freezing. A failed or interrupted run is kept as it is.

**Known in advance:** the quantum reference energies came from this same PySCF version, so matching them shows repeatability only. The separate checks are the rotation, force, CCSD and own-integral comparisons. Tolerances were set after seeing trial results. Structure thresholds were set after looking at these two files.
