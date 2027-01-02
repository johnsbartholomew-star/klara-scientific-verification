# Blind test, round 02 · plan

**Question:** after the fixes that [round 01](round-01/RESULT.md) called for, does version 0.2.0 catch faults it has never seen?

**Locked:** every file named in `plans/version-0.2.0.json`, SHA-256 `25fc8a2da9cea5fe97d6ab6704cfb50a06cd8afefd313122a25c3828d152085b`, and the blind test's own tools and brief. Combined digest: `8c4f7327830554cdf7525b85cb63a303672059fefece4b506c30ab4f6a05e0f8`. Every step refuses to run if it changes. No changes until the scores are published.

Everything works as in the [round 01 plan](PRE_TEST.md), including the pass bar, except what follows.

- **New files.** The seed is drand quicknet round `35355354`, due 2027-01-02 05:57:06 UTC. It does not exist when this plan is published.
- **New faults.** Grok 4.7 in the same sandbox, and a fresh Claude agent without one. Neither is told about round 01. Its items and answers are public, so the sandbox matters. The Claude agent is told not to look anything up. Grok's own login folder still holds its session from round 01, which it is not told about.
- **Tolerances in the brief.** Coordinates 0.02 angstrom, occupancy 0.02, B-factor 0.1. Smaller differences are not faults.
- **Part A for structures is stricter.** Each file is now judged alone, as a user would do it. Its mmCIF version is then compared with its PDB version, and the two must count as the same structure. Files that pass that comparison go to the authors, in draw order.

## The bar, unchanged

With each author: at most 2 of 48 faults missed, at least 44 caught, at most 1 of 24 harmless changes rejected, at least 22 accepted. The round is passed only if both authors' sets pass.

## Known before the draw

- The checkers were improved with round 01's items in view. Replaying those items now gives 95 of 96 faults caught and no false alarms. That is a regression check and not evidence of how well this version does on new faults.
- Limits for protein geometry were set on 76 other random PDB files.
- A reviewer agent attacked this version before it was locked and found 16 problems. Most were fixed. The rest are in the list below or are limits of the published methods.
- A practice run with an old beacon round (30000002) found two false alarms, which were fixed before locking.
- We expect these to pass wrongly: a wrong written chemical name in an SDF, wrong hydrogen-bond counts there, a whole section of header records left out, and an atom line changed between ATOM and HETATM.
- This is the second attempt at the same bar. If it fails too, that is the published result.
