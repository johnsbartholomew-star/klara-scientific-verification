"""Offline verification tests on invented problems only."""

import json
import subprocess
import sys
import tempfile
import unittest
from copy import deepcopy
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

from klara_verify import CheckError, campaign, controls, digest, exercise, impact, problem_pin, verify
from klara_verify.cli import example
from klara_verify.core import encoded, loads
from klara_verify.faults import Control


def repin(packet):
    value = problem_pin(packet["kind"], packet["problem"])
    packet["certificate"]["problem_sha256"] = value
    return value


class CheckCase(unittest.TestCase):
    def fails(self, code, call, *args, **kwargs):
        with self.assertRaises(CheckError) as ctx:
            call(*args, **kwargs)
        self.assertEqual(ctx.exception.code, code)
        return ctx.exception.report()


class ExactTests(CheckCase):
    def setUp(self):
        self.s = example("sensors")
        self.c = self.s["certificate"]
        self.p = example("inequalities")

    def test_pinned_optimum(self):
        got = verify(self.s, expect=self.c["problem_sha256"])
        self.assertEqual(got["expected"], ["10/11", "10/11", "1"])
        self.assertEqual(got["best"], [6, 8, 8])
        self.assertEqual((got["lower"], got["upper"], got["best_pure"], got["orders_checked"]),
                         ("10/11", "10/11", "7/8", 6))

    def test_independent_bitset_enumeration(self):
        # Separately encode the eight sites as bits rather than weighted sets.
        masks = {"A": 63, "B": 71, "C": 184}
        table = {}
        for order in permutations("ABC"):
            covered = 0
            row = []
            for k in order:
                covered |= masks[k]
                row.append(covered.bit_count())
            table[order] = row
        maxima = list(map(max, zip(*table.values())))
        rates = {o: [Fraction(n, m) for n, m in zip(row, maxima)] for o, row in table.items()}
        lower = max(min((i * a + (11 - i) * b) / 11 for a, b in zip(x, y))
                    for x, y, i in product(rates.values(), rates.values(), range(12)))
        upper = min(max((i * x[0] + (11 - i) * x[1]) / 11 for x in rates.values()) for i in range(12))
        self.assertEqual(lower, upper)
        self.assertEqual(str(lower), verify(self.s)["value"])

    def test_upper_checks_orders_outside_mixture(self):
        # B-first is not the only challenger. Replace it with C-first then
        # check the returned counterexample is an order outside the mixture.
        self.c["mix"][1]["order"] = ["C", "B", "A"]
        self.c["dual"] = [0, 1, 0]
        err = self.fails("upper_bound", verify, self.s)
        self.assertNotIn(err["order"], [row["order"] for row in self.c["mix"]])

    def test_invalid_denominators_and_mass(self):
        for x in [0.9, "10.0", "1/0", False, None, "1e2", "1/-1", "10/011", "9"*13, []]:
            with self.subTest(x=x):
                self.c["value"] = x
                self.fails("number", verify, self.s)
        self.c["value"] = "10/11"
        self.c["dual"] = [1, -1, 1]
        self.fails("mass", verify, self.s)

    def test_wrong_claim_on_both_sides(self):
        for claim, code in [("91/100", "lower_bound"), ("90/100", "upper_bound")]:
            self.c["value"] = claim
            self.assertEqual(self.fails(code, verify, self.s)["status"], "rejected")

    def test_problem_substitution_and_external_pin(self):
        expected = self.c["problem_sha256"]
        for site in self.s["problem"]["sites"]:
            site["weight"] *= 2
        self.fails("problem_pin", verify, self.s)
        repin(self.s)
        self.assertEqual(verify(self.s)["value"], "10/11")
        self.fails("problem_pin", verify, self.s, expect=expected)

    def test_unsupported_scope_and_invalid_labels(self):
        for choices, code in [(["A"] * 8, "choice_limit"), (["A", "A", "A"], "choices"),
                              (["A", "B"], "site"), (["A", "B", {}], "identifier")]:
            self.s["problem"]["choices"] = choices
            repin(self.s)
            self.fails(code, verify, self.s)
        self.s = example("sensors")
        self.s["problem"]["sites"][0]["weight"] = True
        repin(self.s)
        self.fails("weight", verify, self.s)

    def test_seven_choices_boundary(self):
        names = list("ABCDEFG")
        self.s["problem"] = {"choices": names, "sites": [{"weight": 3, "covers": names}]}
        self.c.update(mix=[{"order": names, "mass": 1}], value=1, dual=[1] + [0] * 6)
        repin(self.s)
        self.assertEqual(verify(self.s)["orders_checked"], 5040)
        self.assertEqual(campaign(self.s)["status"], "passed")

    def test_strict_contradiction(self):
        self.assertEqual(verify(self.p)["contradiction"], "0 < 0")

    def test_weak_at_equality_has_solution(self):
        self.p["problem"]["rows"][2]["op"] = "<="
        repin(self.p)
        self.fails("no_contradiction", verify, self.p)

    def test_weak_negative_rhs(self):
        self.p["problem"]["rows"][2].update(op="<=", b="-2/3")
        repin(self.p)
        self.assertEqual(verify(self.p)["contradiction"], "0 <= -1/6")

    def test_zero_multiplier_does_not_create_strictness(self):
        self.p["problem"]["rows"][2]["op"] = "<="
        self.p["problem"]["rows"].append({"a": [1, 1], "op": "<", "b": 8})
        self.p["certificate"]["multipliers"].append(0)
        repin(self.p)
        self.fails("no_contradiction", verify, self.p)

    def test_uncancelled_variable(self):
        self.p["certificate"]["multipliers"][0] = 2
        self.assertEqual(self.fails("residual", verify, self.p)["residual"], ["1", "1"])

    def test_json_boundary(self):
        for data, code in [(b'{"x":1,"x":1}', "duplicate_key"), (b'1e5', "number"),
                           (b'NaN', "number"), (b'1' * 13, "number"),
                           (b'[]x', "json"), (b' ' * 2000001, "size_limit")]:
            self.fails(code, loads, data)
        self.fails("fields", verify, {**self.s, "bonus": True})


class FaultTests(CheckCase):
    def test_replay_and_preservation(self):
        for name in ["sensors", "inequalities"]:
            p = example(name)
            before = encoded(p)
            first = campaign(p)
            self.assertEqual(first, campaign(p))
            self.assertEqual(first["status"], "passed")
            self.assertGreater(first["counts"]["retained"], 0)
            self.assertGreater(first["counts"]["detected"], 0)
            for t in first["trials"]:
                case = Control(t["name"], tuple(t["path"]), t["replacement"], t["expected"])
                self.assertEqual(digest(case.apply(p)), t["sha256"])
            self.assertEqual(encoded(p), before)

    def test_broken_checker_cannot_pass(self):
        p = example("sensors")
        weak = exercise(p, controls(p), lambda _: {"status": "verified"})
        self.assertEqual(weak["status"], "failed")
        self.assertEqual(weak["counts"]["escape"], 9)
        def reject_all_edits(other):
            if other != p:
                raise CheckError("fields", "Pretend all edits were detected")
            return verify(other)
        blanket = exercise(p, controls(p), reject_all_edits)
        self.assertGreater(blanket["counts"]["unexpected"], 0)
        self.assertEqual(blanket["status"], "failed")

    def test_python_alias_edits_only_one_path(self):
        packet = example("sensors")
        packet["certificate"]["mix"][0]["order"] = packet["problem"]["choices"]
        case = Control("Duplicate", ("certificate", "mix", 0, "order", 0), "B", "permutation")
        changed = case.apply(packet)
        self.assertEqual(changed["problem"], packet["problem"])
        self.fails("permutation", verify, changed)

    def test_controls_require_real_change(self):
        p = example("sensors")
        self.fails("no_change", exercise, p, [Control("No-op", ("kind",), p["kind"], "verified")])
        self.fails("empty", exercise, p, [])
        self.fails("seed", campaign, p, -1)

    def test_crashes_propagate(self):
        p = example("inequalities")
        def broken(other):
            if other != p:
                raise RuntimeError("deliberate")
            return verify(other)
        with self.assertRaises(RuntimeError):
            exercise(p, controls(p), broken)

    def test_seed_selects_location(self):
        self.assertGreater(len({campaign(example("sensors"), i)["trials"][4]["sha256"]
                                for i in range(16)}), 1)


class MapTests(CheckCase):
    def setUp(self):
        self.g = example("map")

    def test_all_128_withdrawal_sets(self):
        baseline = deepcopy(self.g)
        names = [x["id"] for x in self.g["nodes"]]
        for k in range(len(names) + 1):
            for removed in combinations(names, k):
                good = {x["id"] for x in self.g["nodes"] if x.get("given")} - set(removed)
                for _ in names:
                    good |= {x["id"] for x in self.g["nodes"] if x["id"] not in removed
                             and any(set(path) <= good for path in x.get("routes", []))}
                actual = impact(self.g, removed)
                self.assertEqual(set(actual["supported"]), good)
                self.assertEqual(set(actual["review"]), set(names) - good - set(removed))
        self.assertEqual(self.g, baseline)

    def test_alternative(self):
        self.assertEqual(impact(self.g, ["mix"])["rerouted"], ["lower"])
        self.assertEqual(impact(self.g, ["mix", "table"])["review"], ["lower", "optimum"])
        self.assertEqual(impact(self.g, ["dual"])["review"], ["optimum", "upper"])

    def test_cycle_with_and_without_grounding(self):
        self.g["nodes"][4]["routes"] = [["optimum"]]
        self.assertEqual(impact(self.g)["unsupported"], ["lower", "optimum"])
        self.g["nodes"][4]["routes"].append(["sites", "table"])
        self.assertEqual(impact(self.g)["unsupported"], [])
        self.assertEqual(impact(self.g, ["table"])["review"], ["lower", "optimum"])

    def test_unavailable_and_duplicate(self):
        self.g["nodes"][0]["given"] = False
        self.assertEqual(impact(self.g)["unsupported"], ["lower", "optimum", "sites", "upper"])
        self.assertEqual(impact(self.g, ["dual"])["review"], [])
        self.g["nodes"].append(self.g["nodes"][0])
        self.fails("duplicate_node", impact, self.g)

    def test_unresolved_and_empty(self):
        self.fails("unknown_node", impact, self.g, ["abc"])
        for path, code in [([], "empty"), (["mix", "mix"], "duplicate_edge"), (["bad"], "reference")]:
            self.g["nodes"][4]["routes"] = [path]
            self.fails(code, impact, self.g)

    def test_long_chain(self):
        nodes = [{"id": "n0", "label": "root", "given": True}]
        nodes.extend({"id": f"n{i}", "label": "step", "routes": [[f"n{i-1}"]]} for i in range(1, 10000))
        self.assertEqual(len(impact({"kind": "map-v1", "nodes": nodes}, ["n0"])["review"]), 9999)


class CliTests(unittest.TestCase):
    def run_cli(self, *args, expected=0):
        p = subprocess.run([sys.executable, "-B", "-m", "klara_verify", *args],
                           capture_output=True, text=True, timeout=15)
        self.assertEqual(p.returncode, expected, p.stderr + p.stdout)
        return json.loads(p.stdout)

    def test_demo(self):
        got = self.run_cli("demo")
        self.assertEqual(got["status"], "passed")
        self.assertEqual(got["withdraw_both"]["review"], ["lower", "optimum"])

    def test_campaign_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "case.json"
            r = Path(tmp) / "controls.json"
            p.write_bytes(encoded(example("sensors")))
            receipt = self.run_cli("faults", p, "--seed", "42")
            r.write_text(json.dumps(receipt, indent=4), encoding="utf-8")
            self.assertEqual(self.run_cli("replay", p, r)["receipt_sha256"], digest(receipt))
            receipt["counts"]["escape"] = False  # compares equal to 0 in Python
            r.write_bytes(encoded(receipt))
            self.assertEqual(self.run_cli("replay", p, r, expected=1)["code"], "receipt_mismatch")
            p.write_bytes(encoded(example("inequalities")))
            self.run_cli("replay", p, r, expected=1)

    def test_map_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "graph.json"
            r = Path(tmp) / "impact.json"
            p.write_bytes(encoded(example("map")))
            receipt = self.run_cli("map", p, "--without", "mix")
            r.write_bytes(encoded(receipt))
            self.assertEqual(self.run_cli("replay", p, r)["status"], "matched")
            receipt["rerouted"] = []
            r.write_bytes(encoded(receipt))
            self.run_cli("replay", p, r, expected=1)
            r.write_bytes(b"{}")
            self.run_cli("replay", p, r, expected=2)

    def test_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "input.json"
            data = example("sensors")
            p.write_bytes(encoded(data))
            before = p.read_bytes()
            self.assertEqual(self.run_cli("pin", p)["problem_sha256"], data["certificate"]["problem_sha256"])
            self.assertEqual(self.run_cli("verify", p)["status"], "verified")
            self.assertEqual(self.run_cli("faults", p)["status"], "passed")
            self.assertEqual(p.read_bytes(), before)
            self.run_cli("verify", p, "--expect", "mismatch", expected=1)
            p.write_bytes(encoded(example("map")))
            self.assertEqual(self.run_cli("map", p, "--without", "sites")["supported"], ["dual", "mix", "table"])
            p.write_bytes(b"[]")
            self.run_cli("verify", p, expected=2)
            self.run_cli("map", p.with_suffix(".missing"), expected=2)


if __name__ == "__main__":
    unittest.main()
