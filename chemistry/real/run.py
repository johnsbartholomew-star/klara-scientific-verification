"""Run the lab on documented real mistakes and on AI-generated molecules.

python3 -B real/run.py get     download the public files once into real/files (about 11 MB)
python3 -B real/run.py check   check them and print the table kept in RESULTS.json
"""
import csv
import gzip
import hashlib
import io
import json
import sys
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from klara_chem.__main__ import inspect

FILES, CASES = HERE/"files", json.loads((HERE/"cases.json").read_text())


def get():
    FILES.mkdir(exist_ok=True)
    for name, f in CASES["files"].items():
        if not (FILES/name).is_file():
            data = urllib.request.urlopen(f["url"]).read()
            data = gzip.decompress(data) if f["url"].endswith(".gz") else data
            if hashlib.sha256(data).hexdigest() != f["sha256"]:
                raise SystemExit(f"{name}: the public file differs from the one recorded")
            (FILES/name).write_bytes(data)
    print(len(CASES["files"]), "files ready")


def brief(path, original=None):
    r = inspect(path, original)["results"][0]
    return dict(verdict=r["verdict"], problems=[p["code"] for p in r["problems"]], not_checked=[p["code"] for p in r["not_checked"]],
                notes={n["code"]: len(n["where"]) for n in r["notes"] if n["code"] != "others"})


def verdict(alone, right, against):
    """What a user would have learned. Only chain-link notes count, and only if the corrected file is free of them."""
    new = sorted(set(alone["problems"]) - set(right["problems"] if right else ()))
    links = [k for k in ("twisted", "cis") if right and k in alone["notes"] and k not in right["notes"]]
    if new:
        return "flagged alone: " + ", ".join(new)
    if links:
        return "noted alone: " + ", ".join(links)
    return "found only against the corrected file" if against and against["problems"] else "missed"


def proteins():
    out = []
    for c in CASES["proteins"]:
        wrong, right = FILES/c["wrong"], FILES/c["right"] if c.get("right") else None
        alone, fixed = brief(wrong), brief(right) if right else None
        against = brief(wrong, right) if right and c.get("same_numbering", True) else None
        out.append(dict(c, alone=alone, corrected_alone=fixed, against_corrected=against, outcome=verdict(alone, fixed, against)))
    return out


def molecules():
    out = []
    for c in CASES["molecules"]:
        paths = {}
        for side in ("wrong", "right"):
            paths[side] = FILES/f"{c['name'].split()[0].lower()}-{side}.json"
            paths[side].write_text(json.dumps(dict(c[side], name=c["name"])))
        alone, fixed, against = brief(paths["wrong"]), brief(paths["right"]), brief(paths["wrong"], paths["right"])
        out.append(dict(name=c["name"], wrong_cid=c["wrong"]["cid"], right_cid=c["right"]["cid"], source=c["source"],
                        outcome=verdict(alone, fixed, against), against=against["problems"]))
    return out


def generated():
    """488 molecules made by an AI model, each with verdicts from PoseBusters, published by other people."""
    with zipfile.ZipFile(FILES/"generated.zip") as z:
        sdf = z.read("zenodo/braf/generation/3OG7_n500.sdf")
        rows = list(csv.DictReader(io.TextIOWrapper(z.open("zenodo/braf/posebusters/n500_posebusters.csv"))))
    (FILES/"generated.sdf").write_bytes(sdf)
    ours = inspect(FILES/"generated.sdf", None)["results"]
    pairs = dict(bond_length=("bond_lengths",), bond_angle=("bond_angles",), self_clash=("internal_steric_clash",),
                 flatness=("aromatic_ring_flatness", "double_bond_flatness"), sdf_damaged=("sanitization",))
    table = {k: dict(both_ok=0, both_bad=0, only_ours_bad=0, only_theirs_bad=0) for k in pairs}
    for r, o in zip(rows, ours, strict=True):
        found = {p["code"] for p in o["problems"]}
        for k, names in pairs.items():
            if "sdf_damaged" in found and k != "sdf_damaged" or "" in [r[n] for n in names]:
                continue
            bad = not all(r[n] == "True" for n in names)
            table[k][{(0, 0): "both_ok", (1, 1): "both_bad", (1, 0): "only_ours_bad", (0, 1): "only_theirs_bad"}[k in found, bad]] += 1
    agree = sum(v["both_ok"]+v["both_bad"] for v in table.values())
    return dict(molecules=len(ours), ours={v: sum(o["verdict"] == v for o in ours) for v in ("pass", "fail", "unverified")},
                table=table, agreed=agree, compared=sum(sum(v.values()) for v in table.values()))


if __name__ == "__main__":
    if sys.argv[1:] == ["get"]:
        get()
    else:
        print(json.dumps(dict(proteins=proteins(), molecules=molecules(), generated=generated()), indent=1))
