"""CLI output is JSON. The offline examples are included in the wheel."""

import argparse
import json
import sys
from importlib.resources import files

from .certificates import verify
from .core import CheckError, digest, encoded, load, loads, problem_pin
from .faults import campaign
from .graph import impact


def example(name):
    return loads(files("klara_verify").joinpath("examples", name + ".json").read_bytes())


def demo():
    sensors, inequalities = example("sensors"), example("inequalities")
    trials = [campaign(p) for p in (sensors, inequalities)]
    return {
        "status": "passed" if all(x["status"] == "passed" for x in trials) else "failed",
        "coverage": verify(sensors),
        "inequalities": verify(inequalities),
        "controls": [t["counts"] for t in trials],
        "withdraw_mix": impact(example("map"), ["mix"]),
        "withdraw_both": impact(example("map"), ["mix", "table"]),
    }


def replay(data, receipt):
    """Recompute an entire report. Never treat a receipt's verdict as evidence."""
    if type(data) is not dict or type(receipt) is not dict:
        raise CheckError("shape", "Expected JSON objects for input and receipt")
    if data.get("kind") == "map-v1":
        actual = impact(data, receipt.get("withdrawn"))
    else:
        actual = campaign(data, receipt.get("seed"))
    if encoded(actual) != encoded(receipt):
        raise CheckError("receipt_mismatch", "Recomputed receipt differs", "rejected",
                         supplied=digest(receipt), recomputed=digest(actual))
    return dict(status="failed" if actual["status"] == "failed" else "matched",
                receipt_sha256=digest(actual), result=actual["status"])


def _cli():
    parser = argparse.ArgumentParser(prog="klara-verify", description="Offline mathematical verification")
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("demo", help="Run the two bundled cases and withdraw support")
    for action, help_text in [
        ("verify", "Check a certificate with exact arithmetic"),
        ("pin", "Compute a problem digest without checking a certificate"),
        ("faults", "Run a deterministic control campaign"),
        ("map", "Trace the effects of withdrawing premises or claims"),
        ("replay", "Recompute a campaign or impact receipt from its input and compare"),
    ]:
        group = commands.add_parser(action, help=help_text)
        group.add_argument("input", help="Local JSON file")
        if action == "verify":
            group.add_argument("--expect", metavar="SHA256", help="Expected problem digest from outside the packet")
        if action == "faults":
            group.add_argument("--seed", type=int, default=17)
        if action == "map":
            group.add_argument("--without", action="append", default=[], metavar="ID")
        if action == "replay":
            group.add_argument("receipt", help="A complete faults or map JSON report")
    args = parser.parse_args()
    if args.action == "demo":
        return demo()
    data = load(args.input)
    if args.action == "verify":
        return verify(data, expect=args.expect)
    if args.action == "faults":
        return campaign(data, args.seed)
    if args.action == "map":
        return impact(data, args.without)
    if args.action == "replay":
        return replay(data, load(args.receipt))
    if type(data) is not dict or "kind" not in data or type(data.get("problem")) is not dict:
        raise CheckError("shape", "Supply kind and problem")
    return {"status": "computed", "problem_sha256": problem_pin(data["kind"], data["problem"])}


def main():
    try:
        report = _cli()
    except CheckError as exc:
        report = exc.report()
    except OSError as exc:
        report = {"status": "invalid", "code": "io", "message": exc.strerror or "Cannot read file"}
    except RecursionError:
        report = {"status": "unsupported", "code": "depth", "message": "Input too deeply nested"}
    print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False))
    if report["status"] in ("failed", "rejected"):
        return 1
    if report["status"] in ("invalid", "unsupported"):
        return 2
    return 0
