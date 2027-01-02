# Similar work

We looked on 2027-01-02 with seven web searches. We read the first two papers below. The rest we know only from search results. Searches can miss things, so this list does not show that we are first.

| Work | What it does | How ours differs |
|---|---|---|
| [PoseBusters](https://pmc.ncbi.nlm.nih.gov/articles/PMC10901501/) (2024) | Checks whether AI-made 3D molecules are physically possible | We use its published limits for our 3D shape check. Its paper reports no planted-error test of the checker itself. |
| [Verification by design for AI-generated scientific software](https://arxiv.org/abs/2612.04471) (2026) | Plants 13 faults and neutral edits in materials-science code, with acceptance rules fixed first | The closest idea to ours. Its faults were chosen by its author. It covers crystal elasticity, not molecules or proteins. |
| [MolErr2Fix](https://arxiv.org/abs/2509.00063) (2025) | Tests whether language models spot errors in written descriptions of molecules | It tests language models, not file checkers |
| [checkMySequence](https://pmc.ncbi.nlm.nih.gov/articles/PMC10306063/) (2023) | Finds sequence shifts in protein models using the experimental data | It can catch shifts that our lab misses, because it uses the data behind the model |
| [MolProbity](https://pmc.ncbi.nlm.nih.gov/articles/PMC5734394/) and wwPDB validation reports | The standard quality checks for protein structures | Far more complete than our protein checks. Use them for real structure work. |
| ChEMBL and PubChem curation pipelines | Check and standardize millions of molecule records | Built for databases. Ours is small and shows its own failures. |

What we did not find is a published test that plants hidden faults, chosen by someone else, in both molecule and protein files and then scores the checker. That is what the [blind test](blind/) does.
