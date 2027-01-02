"""Blind test of the locked checkers. Steps: draw, screen, pack, seal, judge, score.

Public randomness picks the files, an outside author plants the changes, and the answer key
stays closed until the verdicts are saved. Nothing in klara_chem changes between draw and score.
"""
import argparse
import hashlib
import json
import random
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PLAN = ROOT/"plans/version-0.2.1.json"
sys.path.insert(0, str(ROOT))
from klara_chem import __main__ as cli, receipts as R

CHAIN = "52db9ba70e0cc0f6eaf7803dd07447a1f5477735fd3f661792ba94600c84e971"  # drand quicknet
GENESIS, PERIOD = 1692803367, 3
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
FIELDS = dict(SMILES="smiles", InChI="inchi", InChIKey="inchikey", MolecularFormula="formula", MonoisotopicMass="mass")
# Textbook shapes in angstrom. The beacon stretches or squeezes each one by 0.85 to 1.25.
SHAPES = {
    "H2": (0, "H 0 0 0; H 0 0 .741"), "HeH+": (1, "He 0 0 0; H 0 0 .774"),
    "H3+": (1, "H 0 0 0; H .873 0 0; H .4365 .756 0"), "BH": (0, "B 0 0 0; H 0 0 1.232"),
    "HF": (0, "F 0 0 0; H 0 0 .917"), "Li2": (0, "Li 0 0 0; Li 0 0 2.673"),
    "BeH2": (0, "Be 0 0 0; H 0 0 1.326; H 0 0 -1.326"), "OH-": (-1, "O 0 0 0; H 0 0 .964"),
    "NH3": (0, "N 0 0 0; H 0 .9377 -.3816; H .8121 -.4689 -.3816; H -.8121 -.4689 -.3816"),
    "CH4": (0, "C 0 0 0; H .6276 .6276 .6276; H -.6276 -.6276 .6276; H -.6276 .6276 -.6276; H .6276 -.6276 -.6276"),
    "N2": (0, "N 0 0 0; N 0 0 1.098"), "CO": (0, "C 0 0 0; O 0 0 1.128")}
SCREEN = dict(molecules=60, structures=40)
ORIGINALS = dict(molecules=24, structures=12, quantum=12)
ENVS = dict(molecules="chem", quantum="chem", structures="struct")
TOOLS = ("BRIEF.md", "blind.py", "judge.py", "sandbox.sh", "validate.py")


def locked(folder=None):
    """One digest for the checkers and these tools. Every later step must find it unchanged."""
    plan = R.load(PLAN)
    R.need(cli.sources() == plan["files"], "the checkers differ from the plan for "+PLAN.stem)
    pin = R.digest(dict(checkers=R.sha256(PLAN), tools={n: R.sha256(HERE/n) for n in TOOLS}))
    R.need(folder is None or R.load(folder/"beacon.json")["rules_sha256"] == pin, "checkers or tools changed after the draw")
    return pin


def fetch(url, body=None):
    """Public data only. Returns None when the record does not exist."""
    for wait in (0, 2, 10, 30, 60):
        time.sleep(wait or 0.25)
        try:
            req = urllib.request.Request(url, data=body, headers={"User-Agent": "klara-chem-blind/1",
                                                                  "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None
        except OSError:
            pass
    raise SystemExit("No answer from "+url)


def save(path, value):
    R.write(path, value)
    return value


def draw(folder, number):
    """Read one beacon value that did not exist when the plan was published."""
    got = json.loads(fetch(f"https://api.drand.sh/{CHAIN}/public/{number}"))
    R.need(got["round"] == number and hashlib.sha256(bytes.fromhex(got["signature"])).hexdigest() == got["randomness"],
           "beacon answer is inconsistent")
    folder.mkdir(parents=True)
    return save(folder/"beacon.json", dict(got, chain=CHAIN, due_unix=GENESIS+(number-1)*PERIOD, rules_sha256=locked()))


def stream(folder, name):
    return random.Random(R.load(folder/"beacon.json")["randomness"]+":"+name)


def pdb_ids():
    def rule(attribute, operator, value):
        return dict(type="terminal", service="text", parameters=dict(attribute=attribute, operator=operator, value=value))
    info = "rcsb_entry_info."
    query = dict(return_type="entry", request_options=dict(return_all_hits=True), query=dict(
        type="group", logical_operator="and", nodes=[
            rule("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
            rule(info+"resolution_combined", "less_or_equal", 2.5),
            rule(info+"selected_polymer_entity_types", "exact_match", "Protein (only)"),
            rule(info+"deposited_polymer_entity_instance_count", "less_or_equal", 2),
            rule(info+"deposited_polymer_monomer_count", "less_or_equal", 300)]))
    found = json.loads(fetch("https://search.rcsb.org/rcsbsearch/v2/query", json.dumps(query).encode()))
    return sorted(x["identifier"].lower() for x in found["result_set"])


def verdict(family, *args):
    """One file, one fresh process. If the process dies, the file could not be checked."""
    done = subprocess.run([str(ROOT/f".venv-{ENVS[family]}/bin/python"), "-I", "-B", str(HERE/"judge.py"), family, *map(str, args)],
                          capture_output=True, text=True, cwd=ROOT,
                          env={k: "1" for k in cli.THREADS} | dict(PATH="/usr/bin:/bin", LC_ALL="C.UTF-8", HOME="/nonexistent"))
    if done.returncode:
        return dict(verdict="unverified", codes=["unverified_crash"], measured=dict(error=done.stderr[-300:]))
    return json.loads(done.stdout)


def screen(folder):
    """Part A. Do the locked checkers accept untouched public files they have never seen?"""
    locked(folder)
    raw, tested, usable = folder/"originals", dict(molecules={}, structures={}, quantum={}), set()
    for d in ("molecules", "structures", "quantum"):
        (raw/d).mkdir(parents=True)
    rng, missing = stream(folder, "molecules"), []
    while len(tested["molecules"]) < SCREEN["molecules"]:
        cid = rng.randint(1, 170_000_000)
        got = fetch(f"{PUBCHEM}{cid}/property/{','.join(FIELDS)}/JSON")
        sdf = got and fetch(f"{PUBCHEM}{cid}/record/SDF?record_type=2d")
        row = json.loads(got)["PropertyTable"]["Properties"][0] if sdf else {}
        if not sdf or not FIELDS.keys() <= row.keys():
            missing.append(cid)
            continue
        path = raw/f"molecules/cid{cid}.json"
        save(path, {v: row[k] for k, v in FIELDS.items()} | dict(sdf=sdf.decode()))
        tested["molecules"][path.stem] = verdict("molecules", path)
    ids, rng = pdb_ids(), stream(folder, "structures")
    order, absent = rng.sample(ids, len(ids)), []
    for name in order:
        if len(tested["structures"]) >= SCREEN["structures"] and len(usable) >= ORIGINALS["structures"]:
            break
        files = {e: fetch(f"https://files.rcsb.org/download/{name}.{e}") for e in ("pdb", "cif")}
        if not all(files.values()):
            absent.append(name)
            continue
        for e, data in files.items():
            (raw/f"structures/{name}.{e}").write_bytes(data)
        pdb, cif = (raw/f"structures/{name}.{e}" for e in ("pdb", "cif"))
        # Alone, as a user would. Then the mmCIF version against the PDB version, which must count as the same structure.
        tested["structures"][name] = dict(verdict("structures", pdb), other_format=verdict("structures", cif, pdb))
        usable |= {name} if tested["structures"][name]["other_format"]["verdict"] == "pass" else set()
    rng = stream(folder, "quantum")
    for name, (charge, shape) in SHAPES.items():
        path = raw/f"quantum/{name}.json"
        made = verdict("quantum", "make", name, charge, shape, round(rng.uniform(0.85, 1.25), 4), path)
        tested["quantum"][name] = verdict("quantum", path) if made["verdict"] == "pass" else made
    chosen = {f: [n for n in t if (n in usable if f == "structures" else t[n]["verdict"] == "pass")][:ORIGINALS[f]]
              for f, t in tested.items()}
    (folder/"pdb-list.txt").write_text("\n".join(ids)+"\n")
    save(folder/"screen.json", dict(results=tested, chosen=chosen, missing_cids=missing, missing_pdb=absent, pdb_list=len(ids),
         files={str(p.relative_to(raw)): R.sha256(p) for p in sorted(raw.rglob("*.*"))}))
    return dict(status="pass", other_format=count(v["other_format"]["verdict"] for v in tested["structures"].values()), drawn={f: count(v["verdict"] for v in t.values()) for f, t in tested.items()},
                chosen={f: len(v) for f, v in chosen.items()})


def count(values):
    values = list(values)
    return {v: values.count(v) for v in sorted(set(values))}


def zipped(path, files):
    with zipfile.ZipFile(path, "x") as z:
        for name, data in sorted(files.items()):
            item = zipfile.ZipInfo(name, date_time=(2027, 1, 1, 0, 0, 0))
            item.create_system, item.external_attr = 3, 0o100644 << 16
            z.writestr(item, data, zipfile.ZIP_DEFLATED, compresslevel=9)


def pack(folder, out):
    """Give the author the chosen originals, the brief and the format check. Nothing about the checkers' code."""
    chosen = R.load(folder/"screen.json")["chosen"]
    for f, names in chosen.items():
        (out/"originals"/f).mkdir(parents=True)
        for n in names:
            e = "pdb" if f == "structures" else "json"
            (out/f"originals/{f}/{n}.{e}").write_bytes((folder/f"originals/{f}/{n}.{e}").read_bytes())
    for n in ("BRIEF.md", "validate.py"):
        (out/n).write_bytes((HERE/n).read_bytes())
    if not (folder/"originals.zip").exists():
        zipped(folder/"originals.zip", {f"{f}/{n}.{e}": (folder/f"originals/{f}/{n}.{e}").read_bytes() for f in chosen
                                        for n in chosen[f] for e in (("pdb", "cif") if f == "structures" else ("json",))}
               | {"pdb-list.txt": (folder/"pdb-list.txt").read_bytes()})
    return dict(status="pass", files=sum(p.is_file() for p in out.rglob("*")))


def seal(folder, work):
    """Fix one author's items and closed answer key by hash, before any checker sees them."""
    folder.mkdir()
    subprocess.run([sys.executable, "-I", "-B", str(HERE/"validate.py"), str(work)], check=True)
    index = R.load(work/"out/index.json")
    items = {i["file"]: (work/"out"/i["file"]).read_bytes() for i in index.values()}
    zipped(folder/"items.zip", items | {"index.json": (work/"out/index.json").read_bytes()})
    return save(folder/"sealed.json", dict(status="pass", key_sha256=R.sha256(work/"out/key.json"), items=len(index),
                items_zip_sha256=R.sha256(folder/"items.zip"), originals_zip_sha256=R.sha256(folder.parent/"originals.zip"),
                rules_sha256=locked(folder.parent)))


def judge(folder):
    """Part B. The locked checkers give a verdict on every sealed item."""
    sealed = R.load(folder/"sealed.json")
    R.need(locked(folder.parent) == sealed["rules_sha256"] and R.sha256(folder/"items.zip") == sealed["items_zip_sha256"]
           and R.sha256(folder.parent/"originals.zip") == sealed["originals_zip_sha256"], "files changed after sealing")
    got = {}
    with tempfile.TemporaryDirectory() as t, zipfile.ZipFile(folder/"items.zip") as items, \
            zipfile.ZipFile(folder.parent/"originals.zip") as originals:
        for i, e in sorted(json.loads(items.read("index.json")).items()):
            item, native = Path(t)/Path(e["file"]).name, Path(t)/"original.pdb"
            item.write_bytes(items.read(e["file"]))
            if e["family"] == "structures":
                native.write_bytes(originals.read(f"structures/{e['original']}.pdb"))
            got[i] = dict(verdict(e["family"], item, *[native]*(e["family"] == "structures")), family=e["family"], original=e["original"])
    save(folder/"verdicts.json", dict(sealed_sha256=R.sha256(folder/"sealed.json"), verdicts=got))
    return dict(status="pass", verdicts=count(v["verdict"] for v in got.values()),
                verdicts_sha256=R.sha256(folder/"verdicts.json"))


def score(folder, key_path):
    """Open the key. Its own labels give the headline score, even where we disagree with one."""
    sealed, got = R.load(folder/"sealed.json"), R.load(folder/"verdicts.json")["verdicts"]
    R.need(R.sha256(key_path) == sealed["key_sha256"], "this is not the key that was sealed")
    key = R.load(key_path)
    if key_path.resolve() != (folder/"key.json").resolve():
        (folder/"key.json").write_bytes(key_path.read_bytes())
    table = {f"{f} {label}": count(got[i]["verdict"] for i in key if key[i]["label"] == label and (f == "all" or got[i]["family"] == f))
             for f in ("all", *ENVS) for label in ("fault", "harmless")}
    faults, harmless = ([i for i in key if key[i]["label"] == x] for x in ("fault", "harmless"))
    missed = [i for i in faults if got[i]["verdict"] == "pass"]
    alarms = [i for i in harmless if got[i]["verdict"] == "fail"]
    bar = dict(missed_faults=len(missed) <= 0.05*len(faults), false_alarms=len(alarms) <= 0.05*len(harmless),
               caught=sum(got[i]["verdict"] == "fail" for i in faults) >= 0.9*len(faults),
               accepted=sum(got[i]["verdict"] == "pass" for i in harmless) >= 0.9*len(harmless))
    save(folder/"score.json", dict(table=table, missed_faults=missed, false_alarms=alarms, bar=bar,
         could_not_check=[i for i in key if got[i]["verdict"] == "unverified"]))
    return dict(status="pass" if all(bar.values()) else "fail", bar=bar, table=table, missed=missed, false_alarms=alarms)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("step", choices=("draw", "screen", "pack", "seal", "judge", "score"))
    a.add_argument("folder", type=Path, help="round folder, or round/author for seal, judge and score")
    a.add_argument("extra", nargs="?", help="beacon round for draw, author's folder for pack and seal, key file for score")
    x = a.parse_args()
    step, extra = globals()[x.step], [] if x.extra is None else [int(x.extra) if x.step == "draw" else Path(x.extra)]
    result = step(x.folder.resolve(), *extra)
    print(json.dumps(result, indent=1, sort_keys=True))
    sys.exit(0 if result.get("status", "pass") == "pass" else 1)
