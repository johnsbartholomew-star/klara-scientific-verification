"""Emit or compare the deterministic report. Timings are kept separately."""

import argparse
import json
import platform
import statistics
import sys
import time
from collections import Counter
from copy import deepcopy
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from klara_verify import CheckError, campaign, digest, impact, problem_pin, verify
from klara_verify.cli import example


def sweep():
    """Change only the four site weights, holding both witnesses and the claim fixed."""
    packet = example("sensors")
    records = []
    for weights in product(range(1, 5), repeat=4):
        for site, value in zip(packet["problem"]["sites"], weights):
            site["weight"] = value
        packet["certificate"]["problem_sha256"] = problem_pin(packet["kind"], packet["problem"])
        try:
            verify(packet)
        except CheckError as err:
            if err.code not in ("lower_bound", "upper_bound"):
                raise
            records.append({"weights": weights, "reason": err.code, **err.details})
        else:
            records.append({"weights": weights, "reason": "verified"})
    return {"counts": dict(Counter(r["reason"] for r in records)),
            "rows_sha256": digest(records), "rows": records}


def exercise():
    coverage = example("sensors")
    limits = example("inequalities")
    report = sweep()
    base = verify(coverage)
    if base["lower"] != base["upper"] or base["lower"] != "10/11" or base["best_pure"] != "7/8":
        raise RuntimeError("The known sensor optimum changed")
    if verify(limits)["contradiction"] != "0 < 0":
        raise RuntimeError("Strict inequality regression")
    cases = [campaign(case) for case in (coverage, limits)]
    if any(result["status"] != "passed" for result in cases):
        raise RuntimeError("One or more controls failed")
    graph = example("map")
    identifiers = [node["id"] for node in graph["nodes"]]
    cutsets = [impact(graph, [k for k, bit in zip(identifiers, bits) if bit])
               for bits in product((0, 1), repeat=len(identifiers))]
    return {"format": "klara-replay-v1", "certificates": [base, verify(limits)],
            "faults": cases, "sweep": report,
            "graph": {"subsets": len(cutsets), "all_states_sha256": digest(cutsets),
                      "example": impact(graph, ["mix", "table"])}}


def benchmark(runs):
    """A repeatable workload. Timings are environment-specific observations."""
    large = example("sensors")
    choices = list("ABCDEFG")
    large["problem"] = {"choices": choices, "sites": [{"covers": [x], "weight": 1} for x in choices]}
    large["certificate"] = {"problem_sha256": problem_pin(large["kind"], large["problem"]),
                            "mix": [{"order": choices, "mass": 1}], "value": "1", "dual": [1] + [0] * 6}
    jobs = {
        "coverage_3": lambda: verify(example("sensors")),
        "coverage_7": lambda: verify(deepcopy(large)),
        "faults_coverage_3": lambda: campaign(example("sensors")),
        "sweep_256": sweep,
        "replay": exercise,
    }
    env = {"python": platform.python_version(), "os": platform.system(), "arch": platform.machine()}
    results = {}
    for name, job in jobs.items():
        expected = digest(job())
        elapsed = []
        for _ in range(runs):
            start = time.perf_counter_ns()
            response = job()
            elapsed.append(time.perf_counter_ns() - start)
            if digest(response) != expected:
                raise RuntimeError(f"Inconsistent output for {name}")
        results[name] = dict(samples_ns=elapsed, median_ns=statistics.median(elapsed),
                             output_sha256=expected)
    return {"format": "klara-benchmark-v1", "environment": env, "warmups": 1,
            "repeats": runs, "clock": "perf_counter_ns", "results": results}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    flags = args.add_mutually_exclusive_group()
    flags.add_argument("--check", action="store_true", help="Compare with results/replay.json")
    flags.add_argument("--benchmark", action="store_true", help="Print a timing record")
    flags.add_argument("--sweep", action="store_true", help="Show the four-weight stress grid")
    args.add_argument("--repeat", type=int, default=5)
    opt = args.parse_args()
    if not 1 <= opt.repeat <= 100:
        args.error("Choose between 1 and 100 repetitions")
    result = benchmark(opt.repeat) if opt.benchmark else sweep() if opt.sweep else exercise()
    out = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if opt.check:
        reference = (ROOT / "results/replay.json").read_bytes()
        if reference != out.encode("ascii"):
            print("Replay differs from the stored result", file=sys.stderr)
            return 1
        print("Replay matched. Canonical result SHA-256", digest(result))
        return 0
    sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
