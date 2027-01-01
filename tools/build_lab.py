"""Render a portable, finite interactive report without a server or dependencies."""

import argparse
import json
import sys
from copy import deepcopy
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from klara_verify import CheckError, campaign, impact, verify
from klara_verify.cli import example


def states():
    sensor, strict, graph = (example(name) for name in ("sensors", "inequalities", "map"))
    trials = []
    for steps in range(12):
        packet = deepcopy(sensor)
        packet["certificate"]["mix"] = [
            {"mass": str(Fraction(weight, 11)), "order": row["order"]}
            for weight, row in zip((steps, 11 - steps), sensor["certificate"]["mix"]) if weight
        ]
        one = Fraction(steps * 6 + (11 - steps) * 4, 11 * 6)
        two = Fraction(steps * 7 + (11 - steps) * 8, 11 * 8)
        try:
            result = verify(packet)
        except CheckError as error:
            if error.code != "lower_bound" or error.details["achieved"] != str(min(one, two)):
                raise
            result = error.report()
        if (min(one, two) == Fraction(10, 11)) != (result["status"] == "verified"):
            raise RuntimeError("Display and verifier disagree")
        trials.append(dict(packet=packet, result=result, one=str(one), two=str(two),
                           guarantee=str(min(one, two))))
    leaves = [node["id"] for node in graph["nodes"] if "given" in node]
    all_maps = [impact(graph, [k for i, k in enumerate(leaves) if mask & (1 << i)])
                for mask in range(1 << len(leaves))]
    campaigns = [campaign(sensor), campaign(strict)]
    if any(x["status"] != "passed" for x in campaigns):
        raise RuntimeError("Review changed controls before publishing")
    return dict(trials=trials, graph=graph, maps=all_maps, campaigns=campaigns)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    page = (ROOT / "web/lab.html").read_text(encoding="utf-8")
    data = json.dumps(states(), sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    if page.count("__KLARA_DATA__") != 1:
        raise RuntimeError("Missing template marker")
    html = page.replace("__KLARA_DATA__", data.replace("<", r"\u003c")).encode("utf-8")
    path = ROOT / "index.html"
    if args.check:
        if path.read_bytes() != html:
            raise SystemExit("The lab is stale")
        print("Offline lab matches freshly computed states")
    else:
        path.write_bytes(html)


if __name__ == "__main__":
    main()
