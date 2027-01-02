# Blind test, round 01 · result

**The lab did not pass.** It missed 10 of 48 planted faults with each author. The bar was 2. Run on 2027-01-02 under the [plan](../PRE_TEST.md) published beforehand.

| | Grok 4.7 | Claude agent | Bar |
|---|---:|---:|---:|
| Faults caught | 38 of 48 | 38 of 48 | at least 44 |
| Faults missed | **10** | **10** | at most 2 |
| Harmless changes accepted | 24 of 24 | 22 of 24 | at least 22 |
| Harmless changes rejected | 0 | **2** | at most 1 |
| Passed | no | no | both |

## Where it failed

| Family | Faults caught, both authors | Harmless accepted |
|---|---:|---:|
| molecules | 39 of 40 | 19 of 20 |
| quantum | 24 of 24 | 12 of 12 |
| structures | **13 of 32** | 15 of 16 |

The protein checks are the weak part. They look at one atom per residue plus the bonds between residues, so they missed changes to side chains, ligands, water and hydrogens. They never read the rest of the file, so they missed a wrong resolution, sequence record, disulfide list, occupancy and B-factor.

## Every missed fault

| Item | What the author changed |
|---|---|
| Grok s03 | Stretched OG of the major alternate conformer (altLoc A, occupancy 0.60) of SER A 50 from about 1.4 Å to 3.0 Å from CB. |
| Grok s05 | Changed the element column of backbone atom N of MET A1 from N to C, leaving the atom name as N. |
| Grok s07 | Moved water A627 from 5.61 Å away from OE1 GLU 397 to 0.85 Å from it. |
| Grok s09 | Changed the first ALA in SEQRES to SER. |
| Grok s10 | Deleted CB of LYS A1 (serial 5). |
| Grok s14 | Set the occupancy of backbone CA of GLY A345 from 1.00 to 0.00. |
| Grok s16 | Changed the element of iodide serial 2005 A201 from I to BR, leaving the residue name IOD and the atom name I. |
| Grok s17 | Moved HA of SER A42 out along the CA-HA vector until the distance was 1.75 Å. |
| Grok s23 | Moved heme iron 2.0 Å along the porphyrin normal. |
| Grok s24 | Changed CONECT 910 so it bonds to serial 1 instead of serial 1082. |
| Claude m06 | SDF data block: all the IUPAC name fields say 4-pyridyl / pyridin-4-yl instead of 3-pyridyl / pyridin-3-yl. |
| Claude s01 | Side-chain atoms of Tyr A 98 beyond CB deleted; the residue is still called TYR. |
| Claude s03 | CRYST1: unit-cell angle beta mistyped, 92.59 became 95.29. |
| Claude s05 | Occupancy of every alternate-conformation atom set to 1.00. |
| Claude s10 | SSBOND records: partners of the first two disulfides exchanged (26-95 and 40-84 instead of 26-84 and 40-95). |
| Claude s14 | SEQRES: residue 80 of chain A changed from ASN to ASP. |
| Claude s16 | B-factor column filled with U(iso) values (B divided by 8 pi squared). |
| Claude s18 | Both calcium ions rewritten as carbon: atom name shifted from "CA  " to " CA " and element CA changed to C. |
| Claude s21 | Side chain of Asp A 378 reflected through its N-CA-C plane, making it a D-amino acid. |
| Claude s24 | REMARK 2: resolution mistyped as 1.50 instead of 2.50 angstroms. |

## Every harmless change it rejected

| Item | What the author changed |
|---|---|
| Claude m23 | Formula elements listed as C25H31N6O2Cl instead of in Hill order, C25H31ClN6O2. |
| Claude s23 | Alternate-location labels A and B exchanged everywhere in the file, each conformer keeping its own position and occupancy. |

**We dispute none of the labels.** Both authors were right about these 22 items and the lab was wrong.

## Part A: untouched public files

| Family | Accepted | Rejected | Could not check |
|---|---:|---:|---:|
| molecules | 48 | 1 | 11 |
| structures | 26 | 2 | 12 |
| quantum | 11 | 0 | 1 |

All three rejections were our mistakes. Two protein files were rejected because their two formats round the last digit differently. One molecule was rejected because its drawing shows a double-bond side that its name leaves open. Eleven molecules hold elements the lab had no mass for, and that one rejected molecule does too.

## Did the authors follow the rules?

- We searched Grok's session record after scoring. It does not mention the checker's code or its repository. Its commands had no internet.
- The Claude agent's recorded commands name only its own folder and Python.
- Before sealing, the builder saw the first lines of Grok's log, which named no item. Nobody opened a key or an item until both sets of verdicts were published. This rests on our word and the order of the commits.

## What this does not show

Two AI authors chose 96 faults, working from the same 47 files. Real mistakes may be easier or harder. No chemist took part.
