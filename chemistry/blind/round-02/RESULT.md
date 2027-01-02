# Blind test, round 02 · result

**Version 0.2.0 passed with both authors.** It caught 95 of 96 planted faults and rejected none of 48 harmless changes. Run on 2027-01-02 under the [plan](../PRE_TEST-02.md) published beforehand.

| | Grok 4.7 | Claude agent | Bar |
|---|---:|---:|---:|
| Faults caught | 48 of 48 | 47 of 48 | at least 44 |
| Faults missed | 0 | 1 | at most 2 |
| Harmless changes accepted | 24 of 24 | 24 of 24 | at least 22 |
| Harmless changes rejected | 0 | 0 | at most 1 |
| Passed | yes | yes | both |

| Family | Faults caught, both authors | Harmless accepted |
|---|---:|---:|
| molecules | 39 of 40 | 20 of 20 |
| quantum | 24 of 24 | 12 of 12 |
| structures | 32 of 32 | 16 of 16 |

**The one miss:** Claude m05 changed a number in a written chemical name inside an SDF. The lab does not check written names. The plan named this gap beforehand.

## Was this round easier?

No. We ran the version from round 01 on these same files afterwards. This comparison was not in the plan.

| | Round 01 version | Version 0.2.0 |
|---|---:|---:|
| Faults caught | 70 of 96 | 95 of 96 |
| Faults missed | 15 | 1 |
| Could not check, faults | 11 | 0 |
| Harmless accepted | 37 of 48 | 48 of 48 |

The files were chosen from those version 0.2.0 can handle, which puts the older version at some disadvantage.

We also read the reason given for every caught fault. Each one fits what the author changed.

## Part A: untouched public files

| Family | Accepted | Rejected | Could not fully check |
|---|---:|---:|---:|
| molecules | 59 | 1 | 0 |
| structures | 24 | 2 | 14 |
| quantum | 12 | 0 | 0 |

**Two of the three rejections were our mistakes.**

- CID 73687651 contains yttrium. Two public mass tables differ by slightly more than our limit.
- 5HFF has an amino acid that exists only in the second of two arrangements. The lab measured its link to the first one and called the chain broken. The real link is a normal 1.34 angstrom.
- 1O30 does have atoms whose stated shares add up to more than one.

Version 0.2.1 fixes both mistakes. The scores on this page belong to version 0.2.0, at commit `7e9fd36`.

For all 40 proteins, the mmCIF and PDB versions counted as the same structure.

## Did the authors follow the rules?

- Grok's session record does not mention the checker's code, its repository or the earlier session. Its commands had no internet.
- The Claude agent's recorded commands name only its own folder and Python.
- Nobody opened a key or an item until both sets of verdicts were published. As before, this rests on our word and the order of the commits.

## What this does not show

- Missing 1 of 96 is consistent with a true miss rate of up to about 5%. Rejecting 0 of 48 is consistent with a true false-alarm rate of up to about 6%. Both apply only to faults like these, and two AI authors may choose alike.
- Proteins were compared with a trusted original. **Without an original, the lab finds far less.** See [real mistakes](../../real/README.md), where it flagged 5 of 11 wrong protein files from the file alone.
- It says nothing about whether a structure is scientifically right. No chemist took part, and nobody outside the project has reviewed this.
