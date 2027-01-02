"""Check the format of a finished set of items. Says nothing about labels."""
import json
import re
import sys
from pathlib import Path

WANT = dict(molecules=("m", 20, 10), structures=("s", 16, 8), quantum=("q", 12, 6))


def problems(work):
    out, bad = work/"out", []
    try:
        index, key = (json.loads((out/n).read_text()) for n in ("index.json", "key.json"))
    except (OSError, ValueError) as e:
        return [f"index.json or key.json: {e}"]
    if index.keys() != key.keys():
        bad.append("index.json and key.json must list the same ids")
    for f, (letter, faults, harmless) in WANT.items():
        labels = [key.get(i, {}).get("label") for i, e in index.items() if e.get("family") == f]
        if sorted(map(str, labels)) != ["fault"]*faults + ["harmless"]*harmless:
            bad.append(f"{f}: need {faults} items labelled fault and {harmless} labelled harmless")
    for i, e in index.items():
        letter = WANT.get(e.get("family"), ("?",))[0]
        kind = "pdb" if letter == "s" else "json"
        if set(e) != {"family", "original", "file"} or not re.fullmatch(letter+r"\d\d", i) or e["file"] != f"items/{i}.{kind}":
            bad.append(f"{i}: check the id, family and file name")
            continue
        source, item = work/f"originals/{e['family']}/{e['original']}.{kind}", out/e["file"]
        if not source.is_file() or not item.is_file() or item.is_symlink():
            bad.append(f"{i}: original or item file is missing")
        elif source.read_bytes() == item.read_bytes():
            bad.append(f"{i}: identical to its original")
        elif kind == "json":
            try:
                if json.loads(item.read_text()).keys() != json.loads(source.read_text()).keys():
                    bad.append(f"{i}: fields differ from the original's")
            except (ValueError, AttributeError) as x:
                bad.append(f"{i}: {x}")
        if not all(isinstance(key.get(i, {}).get(k), str) and key[i][k].strip() for k in ("change", "why")):
            bad.append(f"{i}: the key needs 'change' and 'why'")
    return bad


if __name__ == "__main__":
    found = problems(Path(sys.argv[1] if len(sys.argv) > 1 else "."))
    print("\n".join(found) or "Format OK")
    sys.exit(bool(found))
