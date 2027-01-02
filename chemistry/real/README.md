# Real mistakes

Does the lab notice mistakes that really happened? These files are public. `run.py` downloads them and checks their hashes. Results are in [RESULTS.json](RESULTS.json).

```sh
python3 -B real/run.py get
python3 -B real/run.py check
```

## Protein structures that were corrected or withdrawn

| Entry | What was wrong | What the lab says |
|---|---|---|
| 7OM8 | Two amino acids built with the wrong handedness | **Flagged alone:** an impossible bond length, wrong handedness |
| 4I3H | Chain links twisted or cis where they should be trans | **Noted alone**, not failed: twisted chain links, cis chain links |
| 8V8F | Two chains built backwards | **Noted alone**, not failed: twisted chain links |
| 7BV2 | Nine-residue sequence shift near the end of a chain | Seen only next to the corrected file |
| 7R2V | Alanine 92 modelled as glutamate | Seen only next to the corrected file |
| 6VYO | Four chloride ions modelled as zinc | Seen only next to the corrected file |
| 1FDX | Sequence and numbering error | **Flagged alone:** an impossible bond length, wrong handedness |
| 1PF4 | Whole structure solved in the wrong hand, retracted | **Flagged alone:** a broken chain link |
| 1S7B | Whole structure solved in the wrong hand, retracted | **Missed.** No corrected full-atom file to compare with |
| 2HR0 | Judged more likely than not falsified or fabricated, withdrawn | **Flagged alone:** atoms overlapping impossibly |
| 1BEF | Withdrawn after its paper was retracted in the same case | **Flagged alone:** atoms overlapping impossibly |

"Alone" means it saw only the wrong file, as most users would. A correct-looking file can still be wrong, and this table shows it: 5 of 11 were flagged, 2 got a note, 3 showed up only next to the corrected file and 1 was missed.

A flag can point at a side effect, not at the documented mistake. 1PF4 was flagged for one broken chain link, not for being solved in the wrong hand. Corrected files can be flagged too: the fixed 7OM8 still has overlapping atoms.

Flagging an entry says only that its atoms are in impossible places. It does not show how that happened. The reasons above come from the sources listed in [cases.json](cases.json).

## Molecules whose published structure was wrong

| Molecule | Wrong record | Right record | Source |
|---|---|---|---|
| TIC10 | CID 336423 | CID 73777259 | PubChem lists CID 336423 as TIC-10 Isomer |
| Bosutinib | CID 60202320 | CID 5328940 | https://pmc.ncbi.nlm.nih.gov/articles/PMC3320885 |
| Samoquasine A | CID 135465824 | CID 5748566 | https://doi.org/10.1021/acs.jnatprod.8b00319 |
| Nobilisitine A | CID 12303692 | CID 70698006 | https://doi.org/10.1021/ol102249q |
| Elatenyne | CID 23426475 | CID 60203421 | https://pmc.ncbi.nlm.nih.gov/articles/PMC10711670 |
| Aldingenin C | CID 162977842 | CID 14314413 | https://doi.org/10.1021/jo501228v |

Each wrong structure is a perfectly valid molecule, just not the right one. **No checker can see that from the file alone.** Given the corrected record, the lab reports the difference in all 6 cases.

## Molecules made by an AI model

488 molecules from a public set ([Zenodo 24913687](https://zenodo.org/records/24913687), CC BY 4.0) came with PoseBusters verdicts that other people had already published. We compared ours check by check.

| Check | Both fine | Both bad | Only we object | Only they object |
|---|---:|---:|---:|---:|
| Bond lengths | 389 | 79 | 0 | 0 |
| Bond angles | 377 | 91 | 0 | 0 |
| Runs into itself | 440 | 23 | 0 | 5 |
| Flat rings and double bonds | 464 | 4 | 0 | 0 |
| Readable, valid chemistry | 468 | 20 | 0 | 0 |

The two agree on 2,355 of 2,360 checks.

Our limits are the ones PoseBusters published, so this shows that our code does the same job. It is not independent evidence that the limits are right. We have not explained the 5 differences.
