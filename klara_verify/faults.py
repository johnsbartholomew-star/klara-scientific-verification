"""Mutation controls. Count misses and unexpected failures separately."""

import json
from copy import deepcopy
from dataclasses import dataclass
from random import Random

from .certificates import verify
from .core import CheckError, digest, encoded, rational, require


@dataclass(frozen=True)
class Control:
    """One edit, addressed by dictionary keys and zero-based list indices.

    Expected outcome is a CheckError code or 'verified' for a positive control.
    """
    name: str
    path: tuple
    replacement: object
    expected: str

    def apply(self, packet):
        # A Python caller may share a list between problem and witness.
        # JSON has no aliases. Rebuild the tree so exactly one path changes.
        changed = json.loads(encoded(packet))
        target = changed
        for key in self.path[:-1]:
            target = target[key]
        target[self.path[-1]] = deepcopy(self.replacement)
        require(digest(changed) != digest(packet), "no_change", f"Unchanged control {self.name}")
        return changed


def controls(packet, seed=17):
    """Construct faults that apply to any valid packet of the corresponding kind."""
    verify(packet)
    require(type(seed) is int and 0 <= seed < 2**32, "seed", "Use an unsigned 32-bit seed")
    rng = Random(seed)
    c = packet["certificate"]
    prefix = ("certificate",)
    checks = [
        Control("Break problem binding", prefix + ("problem_sha256",), "0" * 64, "problem_pin"),
        Control("Drop required field", prefix, {"problem_sha256": c["problem_sha256"]}, "fields"),
    ]
    if packet["kind"] == "coverage-v1":
        i = rng.randrange(len(c["mix"]))
        order = c["mix"][i]["order"]
        j = rng.randrange(len(order))
        dual = list(c["dual"])
        k = rng.choice([ix for ix, x in enumerate(dual) if rational(x) > 0])
        dual[k] = 0
        weight = packet["problem"]["sites"][0]["weight"]
        points = rational(c["value"]) * 100
        above, below = int(points) + 1, (points.numerator - 1) // points.denominator
        checks += [
            Control("Inflate the claim", prefix + ("value",), f"{above}/100", "lower_bound"),
            Control("Understate the optimum", prefix + ("value",), f"{below}/100", "upper_bound"),
            Control("Duplicate a choice", prefix + ("mix", i, "order", j),
                    order[(j + 1) % len(order)], "permutation"),
            Control("Zero a mixture weight", prefix + ("mix", i, "mass"), 0, "mass"),
            Control("Delete dual mass", prefix + ("dual",), dual, "mass"),
            Control("Reuse stale proof", ("problem", "sites", 0, "weight"),
                    1 if weight != 1 else 2, "problem_pin"),
            Control("Substitute a decimal", prefix + ("value",), "0.91", "number"),
        ]
        # The order in which distinct mixture components are listed has no meaning.
        new_mix = list(reversed(c["mix"]))
        if new_mix != c["mix"]:
            checks.append(Control("Reorder the mixture", prefix + ("mix",), new_mix, "verified"))
    else:
        weights = c["multipliers"]
        i = rng.choice([ix for ix, x in enumerate(weights) if rational(x) > 0])
        right = packet["problem"]["rows"][0]["b"]
        checks += [
            Control("Remove a multiplier", prefix + ("multipliers",), weights[:-1], "shape"),
            Control("Zero every multiplier", prefix + ("multipliers",), [0] * len(weights), "multiplier"),
            Control("Reverse a sign", prefix + ("multipliers", i), "-1", "multiplier"),
            Control("Reuse stale proof", ("problem", "rows", 0, "b"),
                    1 if rational(right) != 1 else 2, "problem_pin"),
            Control("Use a zero denominator", prefix + ("multipliers", i), "1/0", "number"),
        ]
    path = ("value",) if packet["kind"] == "coverage-v1" else ("multipliers", i)
    original = c["value"] if len(path) == 1 else weights[i]
    f = rational(original)
    alt = f"{f.numerator}/{f.denominator}"
    if alt == original:
        if max(abs(f.numerator), f.denominator) < 5 * 10**11:
            alt = f"{2 * f.numerator}/{2 * f.denominator}"
        else:
            alt = str(f) if f.denominator == 1 else None
    if alt and alt != original:
        checks.append(Control("Equivalent fraction", prefix + path, alt, "verified"))
    return checks


def exercise(packet, cases, checker=verify):
    """Run the real path once per edited packet. Unexpected exceptions propagate."""
    baseline = checker(deepcopy(packet))
    require(baseline["status"] == "verified", "baseline", "Baseline must first verify")
    trials = []
    for case in cases:
        changed = case.apply(packet)
        sha = digest(changed)
        try:
            verdict = checker(changed)
        except CheckError as exc:
            verdict = exc.report()
        accepted = verdict["status"] == "verified"
        actual = "verified" if accepted else verdict["code"]
        if actual == case.expected and accepted == (case.expected == "verified"):
            outcome = "retained" if accepted else "detected"
        elif accepted:
            outcome = "escape"
        else:
            outcome = "unexpected"
        trials.append(dict(name=case.name, path=list(case.path), replacement=case.replacement,
                           sha256=sha, expected=case.expected, observed=actual, outcome=outcome,
                           reason=verdict.get("message", "Valid certificate")))
    require(trials, "empty", "At least one control is required")
    counts = {k: sum(t["outcome"] == k for t in trials)
              for k in ("detected", "escape", "retained", "unexpected")}
    return dict(status="failed" if counts["escape"] or counts["unexpected"] else "passed",
                packet_sha256=digest(packet), counts=counts, trials=trials)


def campaign(packet, seed=17):
    return dict(seed=seed, **exercise(packet, controls(packet, seed)))
