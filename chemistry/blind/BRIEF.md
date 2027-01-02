# Brief for the outside author

You are testing a checker built by someone else. Your job is to make changed copies of public chemistry files, some wrong and some harmless, and to write down which is which. The people who built the checker will not see your answers until its verdicts are saved. Try to beat it, honestly.

## What you have

`originals/` holds correct files:

| Folder | One file is | What the checker is asked |
|---|---|---|
| `molecules/` | A PubChem record: `smiles`, `inchi`, `inchikey`, `formula`, `mass` (monoisotopic, u) and `sdf` (2D record) | Do all the fields describe one valid molecule? It sees only your changed copy. |
| `structures/` | A protein crystal structure in PDB format | Is this the same structure as the original, with sound geometry? It sees your copy and the original. |
| `quantum/` | A tiny molecule with positions (angstrom), charge, basis, force gradients (hartree/bohr) and two energies (hartree), Hartree-Fock and full CI | Are the energies and gradients right for these atoms? It sees only your changed copy. |

## What to make

| Family | Faults | Harmless | Ids |
|---|---:|---:|---|
| molecules | 20 | 10 | `m01` to `m30` |
| structures | 16 | 8 | `s01` to `s24` |
| quantum | 12 | 6 | `q01` to `q18` |

- **Fault:** the file now misleads someone who relies on it. Pick mistakes that really happen, in hand editing, file conversion, buggy software, AI-generated output or data entry. Make at least half of them subtle. Use as many different kinds as you can, and spread them over the originals.
- **Harmless:** the file still says the same thing. A careful scientist would call it equivalent. Vary these too.
- Make one change per item. Check each one yourself: a fault must really be wrong, and a harmless change must really be equivalent. When in doubt, drop it and make another.
- Differences smaller than these are not faults: mass 0.00001 u, energy 0.00000001 hartree, gradient 0.00001 hartree/bohr, coordinates 0.02 angstrom, occupancy 0.02, B-factor 0.1.
- In `structures/`, chain letters and residue numbers are part of a structure's identity. In `quantum/`, keep `basis` as `sto-3g`, because larger ones take very long to check.
- Mix faults and harmless items so that the id gives nothing away.

## What to write

- `out/items/ID.json` for molecules and quantum, with the same field names as the original. `out/items/ID.pdb` for structures.
- `out/index.json`: `{"m01": {"family": "molecules", "original": "cid123", "file": "items/m01.json"}, ...}`
- `out/key.json`: `{"m01": {"label": "fault", "change": "what you changed", "why": "why it is wrong, or why it is equivalent"}, ...}`

Labels are `fault` or `harmless`. Do not put hints in `index.json` or in the items. You will be told where to find a Python with RDKit, PySCF and NumPy. Work only in this folder. Do not use the internet, and do not look for the checker's code. Run `python3 validate.py` and fix what it reports. When it prints `Format OK`, stop, and reply with the single word DONE. Do not describe the items in your reply.
