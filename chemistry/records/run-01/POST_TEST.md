# Recorded run 01 · result

**Outcome: pass on all five tests.** Executed once on 2027-01-02, 00:38:35 to 00:39:14 UTC. Not yet accepted by the owner.

- Plan: `plans/recorded-01.json`, SHA-256 `6f114515c14f8928bb7e26696fc2996c08f919d09cf0b3a1fd407af15d841156`, committed in `4ec61dc` before the run
- Receipts: SHA-256 of `SHA256SUMS` is `b37c8265ce71d878395b2fb35c2c4d381ed36a594f6dc743b6356fc1890f7d20`
- Planted faults: 58 of 58 rejected with the listed codes. Harmless edits: 21 of 21 accepted. Receipt and job scenarios: 22 of 22 as listed.

| Measurement | Largest seen | Allowed |
|---|---:|---:|
| Mass against PubChem, u | 1.7e-7 | 1e-5 |
| Energy change on rotation, shift and reordering, hartree | 8.5e-14 | 1e-8 |
| Analytic against numerical force, hartree/bohr | 3.4e-7 | 1e-5 |
| CCSD against full CI, two electrons, hartree | 5.9e-12 | 1e-7 |
| Separate two-electron code against PySCF, hartree | 1.8e-14 | 1e-8 |

Time 38.7 s. Largest process 125.5 MiB. No resource caps were set.

## What this does not show

The results match the last trial exactly, as expected: the same files and code were used before freezing, and tolerances were set after seeing trials. So this confirms repeatability and is not a blind test. It covers 32 molecules, five small calculations and two protein structures. It says nothing about speed, experimental accuracy, other structures or any GPU worker. No outside reviewer has checked it.
