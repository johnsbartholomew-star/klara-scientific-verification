import copy
import importlib.util
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from klara_chem import contract, receipts as R
from klara_chem.adapter import campaign, state, verdict

CHEM = importlib.util.find_spec("rdkit") is not None
STRUCT = importlib.util.find_spec("Bio") is not None


def packet(name):
    return R.load(ROOT/f"fixtures/{name}.json")


class Receipts(unittest.TestCase):
    def test_nothing_checked_is_never_a_pass(self):
        self.assertEqual(R.combine([]), "unverified")
        self.assertEqual(R.combine(["pass", "unverified"]), "unverified")
        self.assertEqual(R.combine(["unverified", "fail"]), "fail")
        self.assertEqual(R.check_files(ROOT, {})["status"], "unverified")
        with self.assertRaises(R.ReceiptError):
            R.combine(["passed"])

    def test_paths_stay_inside(self):
        for name in ("../x", "/etc/hosts", "a/../../x", "a//b", "./a", "", "a\\b"):
            with self.assertRaises(R.ReceiptError, msg=name):
                R.safe(ROOT, name)

    def test_strict_json(self):
        with tempfile.TemporaryDirectory() as t:
            for i, text in enumerate(('{"a":1,"a":2}', '{"a":NaN}', '{"a":Infinity}')):
                p = Path(t)/f"{i}.json"
                p.write_text(text)
                with self.assertRaises(R.ReceiptError):
                    R.load(p)
        with self.assertRaises(R.ReceiptError):
            R.receipt("x", {}, {}, {}, {}, dict(v=float("nan")), "pass")

    def test_comparison_only_forgives_floats(self):
        self.assertEqual(R.differences(dict(a=1.0), dict(a=1.0+1e-9), 1e-7), [])
        for a, b in ((1.0, 1.1), (1, 2), (1, 1.0), ("x", "y"), (True, 1), ([1], [1, 1]), (dict(a=1), {})):
            self.assertTrue(R.differences(a, b, 1e-7), (a, b))
        self.assertTrue(R.differences(float("nan"), float("nan"), 1e-7))

    def test_unresolved_is_separate_from_failed(self):
        self.assertEqual([state(x) for x in ([], ["unverified_x"], ["unverified_x", "rmsd"])],
                         ["pass", "unverified", "fail"])
        self.assertEqual(verdict(["b", "a", "b"])["code"], "a+b")


class Contract(unittest.TestCase):
    def test_scenarios(self):
        for t in contract.run(packet("contract"), ROOT)[0]["controls"]["trials"]:
            self.assertEqual(t["observed"], t["expected"], t["name"])


def lazy(real, answer):
    """A broken checker: right about the original, then the same answer for everything else."""
    first = []
    def check(p):
        first.append(R.digest(p))
        return real(p) if first[-1] == first[0] else (answer, {})
    return check


class BrokenCheckers(unittest.TestCase):
    def assert_noticed(self, p, controls, real):
        lax = campaign(p, controls, lambda q: ([], {}))
        faults = sum(c.expected != "verified" for c in controls)
        self.assertEqual((lax["status"], lax["controls"]["counts"]["escape"]), ("fail", faults))
        strict = campaign(p, controls, lazy(real, ["rejected"]))
        self.assertEqual((strict["status"], strict["controls"]["counts"]["retained"]), ("fail", 0))
        self.assertEqual(campaign(p, controls, lambda q: (["unverified_x"], {}))["status"], "unverified")

    @unittest.skipUnless(CHEM, "chemistry environment")
    def test_chemistry(self):
        from klara_chem import molecules, quantum
        p = packet("molecules")
        self.assert_noticed(p, molecules.controls(p), molecules.check)
        q = packet("quantum")
        h2 = dict(q["molecules"][0], tolerances=q["tolerances"])
        self.assert_noticed(h2, quantum.controls(h2), quantum.check)

    @unittest.skipUnless(STRUCT, "structure environment")
    def test_structures(self):
        from klara_chem import structures as s
        p, g = packet("scores"), packet("geometry")
        for e, k in zip(p["entries"], g["entries"]):
            m, codes = s.load_entry(ROOT, e["id"])
            self.assertEqual(codes, [])
            a = dict(native=m, model=m, require=e["require"], tolerances=p["tolerances"], usalign_sha256=p["usalign_sha256"])
            self.assert_noticed(a, s.score_controls(a), lambda q: s.score(q, ROOT))
            b = dict(model=m, limits=g["limits"], known_contacts=k["known_contacts"])
            self.assert_noticed(b, s.geometry_controls(b), s.geometry)


@unittest.skipUnless(STRUCT, "structure environment")
class StructureFiles(unittest.TestCase):
    def setUp(self):
        from klara_chem import structures
        self.s, self.native = structures, structures.load_entry(ROOT, "1ubq")[0]

    def read(self, text):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)/"x.pdb"
            p.write_text(text)
            return self.s.read(p)

    def test_round_trip(self):
        self.assertEqual(self.read(self.s.pdb_text(self.native)), (self.native, None))

    def test_bad_files(self):
        body = self.s.pdb_text(self.native).replace("END\n", "")
        two = "".join(f"MODEL     {i:4d}\n{body}ENDMDL\n" for i in (1, 2))+"END\n"
        self.assertEqual(self.read(two)[1], "unverified_model_count")
        lines = body.splitlines()
        lines[3] = lines[3][:30]+"   x.yyy"+lines[3][38:]
        self.assertEqual(self.read("\n".join(lines))[1], "unreadable")
        self.assertIsNotNone(self.read("not a structure\n")[1])

    def test_missing_scorer_is_unverified(self):
        p = packet("scores")
        a = dict(native=self.native, model=self.native, require=["rmsd", "tm_score"], tolerances=p["tolerances"],
                 usalign_sha256=p["usalign_sha256"])
        with tempfile.TemporaryDirectory() as empty:
            self.assertEqual(self.s.score(a, empty)[0], ["unverified_usalign_missing"])

    def test_two_rmsd_methods_agree_on_a_bad_model(self):
        p = packet("scores")
        bent = self.s.transform(self.native, self.s.turn(20, (1, 0, 0)), start=38)
        a = dict(native=self.native, model=bent, require=["rmsd", "tm_score"], tolerances=p["tolerances"],
                 usalign_sha256=p["usalign_sha256"])
        codes, got = self.s.score(a, ROOT)
        self.assertEqual(codes, ["rmsd", "tm_score"])
        self.assertGreater(got["rmsd_angstrom"], 1)
        self.assertLessEqual(abs(got["rmsd_angstrom"]-got["usalign_rmsd_angstrom"]), 0.01)


class Runner(unittest.TestCase):
    def test_wrong_digest_or_changed_plan_is_refused(self):
        from klara_chem import __main__ as cli
        with tempfile.TemporaryDirectory() as t:
            plan, out = Path(t)/"plan.json", Path(t)/"out"
            pin = cli.freeze(plan)
            with self.assertRaises(R.ReceiptError):
                cli.run(plan, "0"*64, out, True)
            edited = copy.deepcopy(R.load(plan))
            edited["files"]["fixtures/scores.json"] = "0"*64
            bad = Path(t)/"bad.json"
            with self.assertRaisesRegex(R.ReceiptError, "fixtures/scores.json"):
                cli.run(bad, R.write(bad, edited), out, True)
            self.assertFalse(out.exists())
            self.assertEqual(len(pin), 64)

    def test_receipts_name_every_structure_file(self):
        from klara_chem import __main__ as cli
        plan = dict(files=cli.sources())
        on_disk = {f"fixtures/structures/{p.name}" for p in (ROOT/"fixtures/structures").iterdir()}
        for test in ("scores", "geometry", "contract"):
            named = cli.evidence(test, f"fixtures/{test}.json", plan)
            self.assertEqual(named.keys(), on_disk | {f"fixtures/{test}.json"})

    def test_no_machine_details_in_tracked_files(self):
        import subprocess
        files = subprocess.run(["git", "ls-files", "-co", "--exclude-standard"], cwd=ROOT, capture_output=True, text=True)
        # A home folder path, but not a web address such as example.gov/home/.
        private = re.compile("(?<![a-z0-9])/(ho"+"me|us"+"ers)/|klara-"+"render|host"+"hatch|@gm"+"ail")
        for planted in ("open /ho"+"me/someone/x", "'/ho"+"me/someone'", "me@gm"+"ail.com"):
            self.assertTrue(private.search(planted), planted)
        for name in files.stdout.split("\n"):
            if name and (ROOT/name).suffix in (".py", ".md", ".json", ".sh", ".txt"):
                text = (ROOT/name).read_text().lower()
                self.assertIsNone(private.search(text), name)


if __name__ == "__main__":
    unittest.main()
