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
        again, code = self.read(self.s.pdb_text(self.native))  # The text holds protein only.
        self.assertEqual((again, code), (dict(chains=self.native["chains"], other=[]), None))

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
        self.assertEqual(codes, ["rmsd", "atom_moved", "tm_score"])
        self.assertGreater(got["rmsd_angstrom"], 1)
        self.assertLessEqual(abs(got["rmsd_angstrom"]-got["usalign_rmsd_angstrom"]), 0.01)


@unittest.skipUnless(STRUCT, "structure environment")
class Proteins(unittest.TestCase):
    """What a user gets for a file of their own."""
    def setUp(self):
        from klara_chem import own, structures
        self.own, self.s, self.path = own, structures, ROOT/"fixtures/structures/1ubq.pdb"
        self.text = self.path.read_text()

    def look(self, text, original=True):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)/"mine.pdb"
            p.write_text(text)
            r = self.own.protein(p, self.path if original else None)
        return r["verdict"], {i["code"] for i in r["problems"]+r["not_checked"]}

    def test_good_files_pass(self):
        for original in (True, False):
            self.assertEqual(self.look(self.text, original), ("pass", set()))

    def test_whole_mirror_image_is_seen_without_an_original(self):
        flipped = self.s.pdb_text(self.s.transform(self.s.read(self.path)[0], self.s.np.diag([1, 1, -1])))
        self.assertEqual(self.look(flipped, False), ("fail", {"handedness"}))

    def test_small_edits_are_seen_against_the_original(self):
        lines = self.text.splitlines()
        water = [n for n in lines if "HOH" not in n or n[:6] != "HETATM"]
        self.assertEqual(self.look("\n".join(water)), ("fail", {"atoms_missing"}))
        tip = next(i for i, n in enumerate(lines) if n[12:26] == " NZ  LYS A   6")
        x = float(lines[tip][30:38])+0.05
        lines[tip] = lines[tip][:30]+f"{x:8.3f}"+lines[tip][38:]
        self.assertEqual(self.look("\n".join(lines)), ("fail", {"atom_moved"}))

    def test_flaws_of_the_original_are_not_held_against_a_copy(self):
        bad = self.s.pdb_text(self.s.transform(self.s.read(self.path)[0], self.s.np.diag([1, 1, -1])))
        with tempfile.TemporaryDirectory() as t:
            a, b = Path(t)/"a.pdb", Path(t)/"b.pdb"
            a.write_text(bad)
            b.write_text(bad)
            self.assertEqual((self.own.protein(a)["verdict"], self.own.protein(a, b)["verdict"]), ("fail", "pass"))

    def test_equivalent_labels_may_be_exchanged(self):
        swap = {" CD1 TYR": " CD2 TYR", " CD2 TYR": " CD1 TYR", " CE1 TYR": " CE2 TYR", " CE2 TYR": " CE1 TYR"}
        lines = [n[:12]+swap.get(n[12:20], n[12:20])+n[20:] if n[:4] == "ATOM" else n for n in self.text.splitlines()]
        self.assertEqual(self.look("\n".join(lines)), ("pass", set()))
        half = {" CD1 TYR": " CD2 TYR", " CD2 TYR": " CD1 TYR"}
        lines = [n[:12]+half.get(n[12:20], n[12:20])+n[20:] if n[:4] == "ATOM" else n for n in self.text.splitlines()]
        self.assertEqual(self.look("\n".join(lines))[0], "fail")

    def test_first_alternative_is_used_throughout(self):
        out = []
        for n in self.text.splitlines():
            if n.startswith("ATOM") and n[22:26] == "  20":
                moved = f"{float(n[30:38])+9:8.3f}"
                out += [n[:16]+"B"+n[17:30]+moved+n[38:], n[:16]+"A"+n[17:]]
            else:
                out.append(n)
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)/"x.pdb"
            p.write_text("\n".join(out))
            self.assertTrue(self.s.agree(self.s.read(p)[0], self.s.read(self.path)[0]))
        # Both copies claim to be fully present, which the record check must notice.
        self.assertIn("occupancy", self.look("\n".join(out))[1])

    def test_residue_present_in_one_arrangement_only(self):
        """As in 5HFF: residue 20 exists only in B, its neighbours in A and B, and the two lie far apart."""
        out = []
        for n in self.text.splitlines():
            number = n[22:26].strip() if n[:4] == "ATOM" else ""
            if number in ("19", "21"):
                far = f"{float(n[30:38])+15:8.3f}"
                out += [n[:16]+"A"+n[17:30]+far+n[38:54]+"  0.60"+n[60:], n[:16]+"B"+n[17:54]+"  0.40"+n[60:]]
            elif number == "20":
                out.append(n[:16]+"B"+n[17:54]+"  0.40"+n[60:])
            else:
                out.append(n)
        verdict, codes = self.look("\n".join(out), False)
        self.assertNotIn("clash", codes)
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)/"x.pdb"
            p.write_text("\n".join(out))
            found = self.s.geometry(dict(model=self.s.read(p)[0], known_contacts=[], limits=packet("geometry")["limits"]))[1]
        self.assertFalse([b for b in found["broken"] if "20" in b], found["broken"])

    def test_ring_shaped_chain_is_not_a_clash(self):
        s = self.s.read(self.path)[0]
        first, last = s["chains"][0]["residues"][0], s["chains"][0]["residues"][-1]
        self.assertEqual(self.s.contacts(s, 0.4, 0.8)[0], [])
        c, n = (next(a for a in r["atoms"] if a[0] == k) for r, k in ((last, "C"), (first, "N")))
        n[2:] = [c[2]+1330, c[3], c[4]]
        near = self.s.contacts(s, 1.2, 1.6)[0]
        self.assertFalse([x for x in near if "MET1:N" in x and "GLY76:C" in x], near)

    def test_modified_residue_stays_in_the_chain(self):
        text = "\n".join("HETATM"+n[6:17]+"MSE"+n[20:] if n[:4] == "ATOM" and n[17:26] == "MET A   1" else n
                         for n in self.text.replace("SEQRES   1 A   76  MET", "SEQRES   1 A   76  MSE").splitlines())
        self.assertEqual(self.look(text, False), ("pass", set()))


@unittest.skipUnless(CHEM, "chemistry environment")
class Molecules(unittest.TestCase):
    def look(self, name, text, original=None):
        from klara_chem import own
        with tempfile.TemporaryDirectory() as t:
            paths = [Path(t)/f"{i}-{name}" for i, x in enumerate((text, original)) if x is not None]
            for p, x in zip(paths, (text, original)):
                p.write_text(x)
            return [(r["verdict"], {i["code"] for i in r["problems"]+r["not_checked"]}) for r in own.main(*paths)]

    def test_lists_and_empty_files(self):
        self.assertEqual(self.look("x.smi", "CCO ethanol\n\nCC(C)(C)(C)C bad\n"), [("pass", set()), ("fail", {"valence"})])
        self.assertEqual(self.look("x.smi", "\n"), [("unverified", {"unverified_empty"})])
        self.assertEqual(self.look("x.sdf", "not a molecule"), [("fail", {"sdf_damaged"})])

    def test_every_record_is_read(self):
        from rdkit import Chem
        blocks = [Chem.MolToMolBlock(Chem.MolFromSmiles(s, sanitize=False)) for s in ("CCO", "CC(C)(C)(C)C")]
        for end in ("$$$$\n", "$$$$ \n", "$$$$\r\n"):
            self.assertEqual([v for v, _ in self.look("x.sdf", end.join(blocks))], ["pass", "fail"], repr(end))
        self.assertEqual(self.look("x.json", json.dumps(dict(SMILES="CCO", InChI="InChI=1S/CH4/h1H4"))), [("fail", {"identifier"})])
        two = "CCO\nCCN\n"
        self.assertEqual([v for v, _ in self.look("x.smi", two, two)], ["pass", "pass"])
        self.assertEqual(self.look("x.smi", two, two+"CCC\n"), [("unverified", {"unverified_count"})])

    def test_hydrogens_in_a_3d_file_are_checked(self):
        from rdkit import Chem
        block = json.loads((ROOT/"fixtures/shapes.json").read_text())["molecules"][0]["sdf"]
        lines = block.split("\n")
        at = next(i for i, n in enumerate(lines[4:], 4) if n[31:33] == "H ")
        lines[at] = "    9.0000    9.0000    9.0000"+lines[at][30:]
        self.assertEqual(self.look("x.sdf", "\n".join(lines)), [("fail", {"bond_length"})])

    def test_formulas_in_other_styles(self):
        for a, b in (("C6H7N.ClH", "C6H8ClN"), ("2ClH.C4H12N2", "C4H14Cl2N2"), ("C\u2086H\u2081\u2082O\u2086", "C6H12O6"), ("OC2H6", "C2H6O")):
            self.assertEqual(R.atoms_in(a), R.atoms_in(b), a)
        for a in ("", "water", "C6H7N.", "C2H6O junk"):
            self.assertIsNone(R.atoms_in(a), a)
        self.assertNotEqual(R.atoms_in("HO-"), R.atoms_in("HO"))

    def test_heavy_element_where_mass_tables_differ(self):
        row = json.dumps(dict(smiles="[CH2-]CC1CCC(C2CCC(C)C(C)C2)CC1.[Y+3]", mass="310.1302276"))
        from klara_chem import molecules as m
        from rdkit import Chem
        from rdkit.Chem import Descriptors
        mol = Chem.MolFromSmiles(json.loads(row)["smiles"])
        mass = Descriptors.ExactMolWt(mol)+Chem.GetFormalCharge(mol)*m.ELECTRON
        # A wrong formula must not excuse a mass that is wrong with it.
        self.assertEqual(self.look("x.json", json.dumps(dict(smiles="CCO", formula="C2H4O", mass="44.026214749"))),
                         [("fail", {"formula", "mass"})])
        for shift, want in ((0, "pass"), (0.001, "fail")):
            self.assertEqual(self.look("x.json", json.dumps(dict(smiles=json.loads(row)["smiles"], mass=f"{mass+shift:.9f}")))[0][0], want)

    def test_ions_and_both_mass_conventions(self):
        for mass, want in (("74.096974391", "pass"), ("74.096425811", "pass"), ("74.095877", "fail")):
            row = json.dumps(dict(smiles="C[N+](C)(C)C", formula="C4H12N+", mass=mass))
            self.assertEqual(self.look("x.json", row)[0][0], want, mass)

    def test_mirror_image_against_an_original(self):
        left, right = (json.dumps(dict(smiles=s)) for s in ("C[C@@H](C(=O)O)N", "C[C@H](C(=O)O)N"))
        self.assertEqual(self.look("x.json", left, right), [("fail", {"different_stereo"})])
        self.assertEqual(self.look("x.json", left, left), [("pass", set())])

    def test_drawing_may_show_a_side_the_name_leaves_open(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem, inchi
        from klara_chem.molecules import drawing
        def block(smiles):
            m = Chem.MolFromSmiles(smiles)
            AllChem.Compute2DCoords(m)
            return Chem.MolToMolBlock(m)
        name = {s: inchi.MolToInchi(Chem.MolFromSmiles(s)) for s in ("CC=CC", "C/C=C/C", "C/C=C\\C", "C[C@@H](C(=O)O)N")}
        self.assertEqual(drawing(block("C/C=C/C"), name["CC=CC"]), [])
        self.assertEqual(drawing(block("C/C=C/C"), name["C/C=C\\C"]), ["sdf_identity"])
        self.assertEqual(drawing(block("CC(C(=O)O)N"), name["C[C@@H](C(=O)O)N"]), ["sdf_identity"])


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
