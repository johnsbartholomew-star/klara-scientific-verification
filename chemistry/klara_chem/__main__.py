"""Check your own file, or freeze a plan, run it once, and replay or recheck the receipts."""
import argparse
import datetime
import json
import os
import platform
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

from . import receipts as R
from .own import MOLECULE, PROTEIN
from .worker import ROOT, TESTS

ENVS = dict(molecules="chem", quantum="chem", shapes="chem", scores="struct", geometry="struct", records="struct", contract="struct")
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def sources():
    names = sorted(str(p.relative_to(ROOT)) for d, g in (("klara_chem", "*.py"), ("fixtures", "**/*"), ("locks", "*"))
                   for p in (ROOT/d).glob(g) if p.is_file())
    return {n: R.sha256(ROOT/n) for n in names + ["PRE_TEST.md"]}


def freeze(out):
    packets = {t: f"fixtures/{t}.json" for t in TESTS}
    plan = dict(schema="klara-chem-plan-1", tests=packets, files=sources(),
                replay_tolerance=1e-7)
    return R.write(out, plan)


def evidence(test, packet, plan):
    """Every file the test reads, so a receipt can be rechecked against all of them."""
    names = [packet] + [n for n in plan["files"] if ENVS[test] == "struct" and n.startswith("fixtures/structures/")]
    return {n: plan["files"][n] for n in sorted(names)}


def launch(test, packet, pin):
    python = ROOT/f".venv-{ENVS[test]}/bin/python"
    if not python.is_file():
        return None, dict(code="unverified_environment_missing")

    # One thread each, so repeated runs give the same bytes.
    env = {k: "1" for k in THREADS} | dict(PATH="/usr/bin:/bin", LC_ALL="C.UTF-8", TZ="UTC", HOME="/nonexistent")
    start = time.monotonic()
    done = subprocess.run([str(python), "-I", "-B", str(ROOT/"klara_chem/worker.py"), test, str(packet), pin],
                          capture_output=True, text=True, env=env, cwd=ROOT, stdin=subprocess.DEVNULL)
    info = dict(exit=done.returncode, seconds=round(time.monotonic()-start, 2), stderr=done.stderr[-4000:])
    if done.returncode:
        return None, dict(info, code="unverified_worker_error")
    return json.loads(done.stdout), info


def run(plan_path, want, out, trial):
    plan = R.load(plan_path)
    R.need(R.sha256(plan_path) == want, "plan differs from the supplied digest")
    R.need(plan.get("schema") == "klara-chem-plan-1", "unknown plan")
    R.need(sources() == plan["files"], "files differ from the frozen plan: " + ", ".join(
        sorted(k for k in sources().keys() | plan["files"].keys() if sources().get(k) != plan["files"].get(k))))
    out.mkdir(parents=True)
    shutil.copyfile(plan_path, out/"plan.json")
    R.need(R.sha256(out/"plan.json") == want, "plan changed while starting")
    R.write(out/"intent.json", dict(plan_sha256=want, trial=trial, started=now(), system=platform.system(),
                                    machine=platform.machine(), python=platform.python_version()))
    begin, summary, timing = time.monotonic(), {}, {}
    for test, packet in plan["tests"].items():
        got, info = launch(test, ROOT/packet, plan["files"][packet])
        cases = got["cases"] if got else []
        status = R.combine([c["status"] for c in cases]) if got else "unverified"
        data = R.load(ROOT/packet)
        rec = R.receipt(test, evidence(test, packet, plan), got["versions"] if got else {},
                        dict(plan_sha256=want, trial=trial, environment=ENVS[test]),
                        data.get("tolerances", data.get("limits", {})),
                        dict(cases=cases) if got else dict(cases=[], code=info["code"]), status)
        R.write(out/f"{test}.json", rec)
        summary[test], timing[test] = status, info
    unchanged = sources() == plan["files"]
    overall = R.combine(list(summary.values()) + ([] if unchanged else ["fail"]))
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    R.write(out/"finish.json", dict(finished=now(), status=overall, tests=summary, files_unchanged=unchanged,
            timing=timing, seconds=round(time.monotonic()-begin, 2),
            largest_process_mib=round(usage.ru_maxrss/(1024 if sys.platform != "darwin" else 1024**2), 1)))
    with (out/"SHA256SUMS").open("x") as f:
        f.writelines(f"{R.sha256(p)}  {p.name}\n" for p in sorted(out.glob("*.json")))
    return dict(status=overall, tests=summary, trial=trial, receipts_sha256=R.sha256(out/"SHA256SUMS"))


def check(folder):
    sums = dict(reversed(x.split("  ")) for x in (folder/"SHA256SUMS").read_text().splitlines())
    files = R.check_files(folder, sums)
    pin, plan = R.sha256(folder/"plan.json"), R.load(folder/"plan.json")
    recs = {t: R.load(folder/f"{t}.json") for t in plan["tests"]}
    found = {t: R.check_receipt(r, ROOT, folder/"inputs") for t, r in recs.items()}
    linked = bool(recs) and R.load(folder/"intent.json")["plan_sha256"] == pin and all(
        r["test"] == t and r["parameters"]["plan_sha256"] == pin and r["inputs"] == evidence(t, plan["tests"][t], plan)
        for t, r in recs.items())
    states = [files["status"], "pass" if linked else "fail"]+[f["status"] for f in found.values()]
    return dict(status=R.combine(states), files=files, receipts_match_plan=linked,
                tests={t: f["status"] for t, f in found.items()},
                changed_inputs=sorted({n for f in found.values() for n in f["files"]["changed"]+f["files"]["missing"]}))


def compare(left, right, tolerance):
    """Two runs of one plan. Same verdicts, numbers within tolerance."""
    for d in (left, right):
        R.need(check(d)["files"]["status"] == "pass", f"damaged run {d.name}")
    plans = [R.load(d/"intent.json")["plan_sha256"] for d in (left, right)]
    R.need(plans[0] == plans[1], "runs used different plans")
    tests = R.load(left/"plan.json")["tests"]
    diff = {t: R.differences(R.load(left/f"{t}.json")["results"], R.load(right/f"{t}.json")["results"], tolerance)
            for t in tests}
    same = {t: R.sha256(left/f"{t}.json") == R.sha256(right/f"{t}.json") for t in tests}
    return dict(status="fail" if any(diff.values()) else "pass", differences=diff, identical_bytes=same)


def inspect(path, original):
    """Your own file. Nothing is saved or sent."""
    kind = path.suffix.lower()
    R.need(kind in PROTEIN + MOLECULE, "use one of these file types: " + " ".join(PROTEIN + MOLECULE))
    for p in filter(None, (path, original)):
        R.need(p.is_file(), f"no such file: {p}")
    R.need(original is None or (original.suffix.lower() in PROTEIN) == (kind in PROTEIN), "compare a protein with a protein")
    python = ROOT/f".venv-{'struct' if kind in PROTEIN else 'chem'}/bin/python"
    R.need(python.is_file(), "run bootstrap.sh first")
    done = subprocess.run([str(python), "-I", "-B", str(ROOT/"klara_chem/own.py"), *map(str, filter(None, (path.resolve(), original and original.resolve())))],
                          capture_output=True, text=True, stdin=subprocess.DEVNULL)
    R.need(done.returncode == 0, "the check stopped: " + done.stderr.strip()[-500:])
    found = json.loads(done.stdout)
    return dict(status=R.combine([f["verdict"] for f in found]), results=found)


def spoken(got):
    """The same result in plain words."""
    title, out = {"pass": "PASS", "fail": "PROBLEM FOUND", "unverified": "COULD NOT FULLY CHECK"}, []
    for r in got["results"]:
        facts = ", ".join(f"{k.replace('_', ' ')}: {' '.join(map(str, v)) if isinstance(v, list) else v}" for k, v in r["facts"].items()
                          if v not in (None, [], "") and k != "inchi")
        out += [f"{title[r['verdict']]}  {r['name']}", *([f"  {facts}"] if facts else [])]
        for mark, group in (("x", "problems"), ("?", "not_checked"), ("-", "notes")):
            for i in r[group]:
                more = f" and {len(i['where'])-5} more" if len(i["where"]) > 5 else ""
                out.append(f"  {mark} {i['says']}" + (f": {'; '.join(i['where'][:5])}{more}" if i["where"] else ""))
    if len(got["results"]) > 1:
        verdicts = [r["verdict"] for r in got["results"]]
        out.append("Total: " + ", ".join(f"{verdicts.count(v)} {title[v].lower()}" for v in title if v in verdicts))
    return "\n".join(out + ["A pass means these checks found nothing wrong. It does not mean the structure is right."])


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def main():
    cli = argparse.ArgumentParser(prog="klara_chem", description=__doc__)
    sub = cli.add_subparsers(dest="action", required=True)
    a = sub.add_parser("freeze")
    a.add_argument("plan", type=Path)
    a = sub.add_parser("run")
    a.add_argument("plan", type=Path)
    a.add_argument("digest")
    a.add_argument("out", type=Path)
    a.add_argument("--trial", action="store_true", help="mark every receipt as a trial")
    sub.add_parser("check").add_argument("run", type=Path)
    a = sub.add_parser("compare")
    a.add_argument("left", type=Path)
    a.add_argument("right", type=Path)
    a.add_argument("--tolerance", type=float, default=1e-7)
    a = sub.add_parser("inspect", help="check a molecule or protein file of your own")
    a.add_argument("file", type=Path)
    a.add_argument("--original", type=Path, help="a trusted version to compare with")
    a.add_argument("--json", action="store_true", help="print JSON in place of words")
    x = cli.parse_args()
    if x.action == "inspect":
        got = inspect(x.file, x.original)
        return got if x.json else dict(status=got["status"], words=spoken(got))
    if x.action == "freeze":
        return dict(status="pass", plan_sha256=freeze(x.plan))
    if x.action == "run":
        return run(x.plan, x.digest, x.out.resolve(), x.trial)
    return check(x.run) if x.action == "check" else compare(x.left, x.right, x.tolerance)


if __name__ == "__main__":
    try:
        result = main()
    except (R.ReceiptError, OSError, ValueError) as exc:
        print(json.dumps(dict(status="unverified", error=str(exc))))
        sys.exit(2)
    print(result["words"] if "words" in result else json.dumps(result, indent=1, sort_keys=True))
    sys.exit(0 if result["status"] == "pass" else 1)
