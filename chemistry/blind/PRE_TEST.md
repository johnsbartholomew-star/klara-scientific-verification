# Blind test, round 01 · plan

**Question:** do the checkers from recorded run 01 still work on files they have never seen, with faults planted by someone who did not build them?

**Locked:** every file named in `plans/recorded-01.json`, SHA-256 `6f114515c14f8928bb7e26696fc2996c08f919d09cf0b3a1fd407af15d841156`. No checker, tolerance or fixture changes until the scores are published. The blind test's own tools and brief are locked with them. Combined digest: `56057a1da373423f78346085b1d6adf11d9b1615dc98919d33e18b00b08e5778`. Every step refuses to run if it changes.

## Who does what

- **Chance picks the files.** The seed is [drand](https://drand.love) quicknet round `35353072`, due 2027-01-02 04:03:00 UTC. This plan is published first, so nobody can know the seed when it is fixed.
- **Two authors plant the changes**, each alone, from [the same brief](BRIEF.md).
  - **Grok 4.7** (xAI) works in a [sandbox](sandbox.sh) that holds only the originals, the brief and Python. Its commands have no internet.
  - **A Claude agent** is less independent. Claude also wrote the checkers, and this agent is told not to look them up but is not sandboxed. Its score is reported separately for that reason.
- **The builder runs the checkers** without opening either answer key. Each key's hash is published before the checkers run. Verdicts are published before the keys.

## Part A: untouched files

| Family | Drawn | Rule |
|---|---|---|
| molecules | 60 | Random PubChem numbers from 1 to 170,000,000. Numbers without a record are skipped and listed. |
| structures | 40, or more until 12 pass | Random order of all X-ray, protein-only PDB entries at 2.5 angstrom or better with one or two chains and at most 300 residues, which keeps the published files small |
| quantum | 12 fixed tiny molecules | Each stretched or squeezed by a random 0.85 to 1.25 |

Part A has no pass bar. It measures how often the lab handles ordinary public files. Structures are compared with themselves here and their own close contacts are excused, so Part A cannot show false alarms for clashes, RMSD, TM-score or DockQ.

Each file counts as accepted, rejected or "could not check". Rejecting an untouched file is a false alarm, unless the public file itself is shown to be wrong, which is then reported next to the raw count.

## Part B: planted changes

The first 24 molecules, 12 structures and up to 12 quantum cases that pass Part A go to the authors. Each author makes 48 faults and 24 harmless changes.

| | Molecules | Structures | Quantum |
|---|---:|---:|---:|
| Faults | 20 | 16 | 12 |
| Harmless | 10 | 8 | 6 |

Part B therefore covers only files the lab can handle: molecules of H, C, N, O, Na, S and Cl, and structures without gaps.

## What counts

| | Checker says fail | Could not check | Checker says pass |
|---|---|---|---|
| Fault | caught | flagged, counted apart | **missed** |
| Harmless | **false alarm** | counted apart | accepted |

**The lab passes with an author if all four hold:**

- at most 2 of 48 faults are missed
- at least 44 of 48 faults are caught
- at most 1 of 24 harmless changes is rejected
- at least 22 of 24 harmless changes are accepted

**It passes the round only if it passes with both authors.** These are counts on a small sample. Missing 2 of 48 is consistent with a true miss rate of up to about 12%. Results are also given per family, because structures are compared with their original and the other two are not.

The author's own labels give the headline score, even where we think a label is wrong. Any disagreement is listed with reasons and never changes the headline.

One attempt per author. If an author cannot finish, that is reported and nobody steps in for it. Each item runs in its own process. If that crashes, or a measurement is not a number, it counts as "could not check". All items, keys, verdicts and scores are published whatever the result.

## Known before the draw

- A practice run with an old beacon round (30000000) and throwaway changes tested the steps. In it, 6 of 12 random molecules could not be checked because they hold elements the lab has no mass for, one of five structures was rejected because its two file formats list atoms differently, and H3+ could not be fully checked. We expect the same kinds of result here.
- The quantum reference numbers come from the same PySCF version that checks them.
- A reviewer agent attacked a draft of this plan, and nine points were fixed before it was locked. It also found these limits by trying them, and they stay in place for this round:
  - Wrong but accepted: a deleted side chain, deleted ligands or waters, one alpha carbon moved 0.01 angstrom, a wrong `name` in a quantum file, wrong extra data lines in an SDF.
  - Harmless but rejected: SMILES with explicit `[H]` atoms, a formula written in another order, coordinates rounded to two decimals.
- Both authors are AI models. Their faults may differ from real ones. No chemist is involved.
- The builder and the sealed keys share one computer. The published hashes show that a key was not changed. They cannot prove that nobody looked.
