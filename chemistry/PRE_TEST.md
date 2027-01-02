# What version 0.2.1 must do

**Question:** does this lab accept correct chemistry and protein-structure files, and reject damaged ones for the right reason?

**Scope:** software checks on public data and planted faults. No new chemistry, no protein folding, no GPU, no paid service, no private study data. A pass does not show that a structure is right, or that a molecule is safe, useful or can be made.

| Test | Must hold on the originals |
|---|---|
| molecules | 32 PubChem molecules: one SMILES and one InChI over 20 atom orders each. InChI, InChIKey, formula and mass fit PubChem. The drawing and its data fields fit the same molecule. |
| quantum | H2, stretched H2, HeH+, LiH and water in STO-3G: energies, forces and full CI agree with their cross-checks, and a formula used as a name fits the atoms |
| shapes | Four PubChem 3D molecules: bond lengths, angles, overlaps and flat groups within PoseBusters' published limits |
| geometry | 1UBQ and 1AY7: chain links, bond lengths, handedness, element names and close contacts |
| scores | 1UBQ and 1AY7: PDB and mmCIF agree. Every atom within 0.02 angstrom of the original, plus RMSD, TM-score and DockQ |
| records | 1UBQ and 1AY7: occupancies, B-factors, sequence, disulfides, bonds, unit cell, resolution and header lines agree with the atoms and with the original |
| contract | Each of 22 receipt and job scenarios ends exactly as listed |

**Controls:** every planted fault must be rejected with its exact listed codes. Every harmless edit must be accepted. One miss, one false rejection or one different code fails the test.

**States:** `pass`, `fail`, `unverified`. A missing tool, crash, unconverged calculation or unsupported check is `unverified`.

**Resources:** no time, memory or CPU caps, by the owner's choice. Each calculation uses one thread so that repeated runs match.

## What changed since recorded run 01

- Masses for 84 elements in place of seven. Ions, hydrogens written out and formulas in any order are accepted.
- Proteins are compared atom by atom, including ligands, water, hydrogens and alternative positions. The rest of a PDB file is read too.
- A 3D shape check for small molecules, and a command to check your own files.
- Most of these changes answer faults that [blind round 01](blind/round-01/RESULT.md) exposed.

## Where the limits come from

- **Bond lengths, handedness, twisted links and severe overlaps in proteins:** set after measuring 76 random PDB entries, listed in `fixtures/residues.json`. Bond lengths and handedness lie outside what those files showed. Two of the files have a severe overlap. Twisted links are only noted, never failed.
- **Small-molecule shapes:** PoseBusters' published limits, unchanged.
- **The rest:** tolerances from recorded run 01, except that RMSD went from 0.001 to 0.01 angstrom so that coordinates rounded to two decimals are accepted.

## Version 0.2.1

[Blind round 02](blind/round-02/RESULT.md) tested version 0.2.0, whose plan is `plans/version-0.2.0.json`. It rejected two good files by mistake. This version fixes those two cases and changes nothing else. It has been replayed on every file from both rounds, but it has not had a blind test of its own.

The [plan for recorded run 01](plans/recorded-01.md) is kept as it was. This version has had trial runs only. It has no recorded run yet, because that needs the owner's approval.
