"""The verifier, the blind test set, the scorer and the prepared answers of tools/lipid_proposal, on an invented lipid class in invented studies.
Textbook structures are used only to test the reading of structures. No measured spectrum, no library entry, no model."""
import copy
import json
from pathlib import Path
import sys
import unittest
from unittest import mock

try:
    import numpy as np
    import pandas as pd
    import rdkit  # noqa: F401
except ImportError:
    raise unittest.SkipTest("numpy, pandas and RDKit are needed for the verifier of tools/lipid_proposal")

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "tools"), str(HERE)]
try:
    import test_lipid_proposal as base
    from lipid_proposal import answers, background, blind, chem, files, foreign, ions, pack, proposal, score, structures, stub, verify
finally:
    del sys.path[:2]

F = chem.read_formula
# a diacylglycerol with a sulfonic acid head group that does not exist in nature
SMILES = "O({R1})CC(O{R2})COC(=O)NCC(O)CS(=O)(=O)O"
CHAINS = [("acyl", [12, 20], [0, 3]), ("acyl", [12, 20], [0, 3])]
HEAD, LOSS = F("C3H8NO4S"), F("C4H7NO5S")
FIXED = structures.fixed_of_class(SMILES, [dict(id="R%d" % i, type="acyl") for i in (1, 2)])[0]
OTHERS = {"XA": [152.9958, 255.2330], "XB": [152.9958, 96.9601], "XC": [140.0118], "XD": [281.2486]}          # ions of invented known classes


def table():
    """A background of 40 invented classes."""
    groups = {}
    for i in range(40):
        own = OTHERS.get("X" + chr(65 + i), [100.0 + i])
        groups[(-1, "X" + chr(65 + i) if i < 26 else "Y%d" % i)] = [(np.array(own), np.ones(len(own)), 700.0 + i)] * 20
    return background.table(groups)


def kwargs_of_world():
    return dict(FIXED=FIXED, HEAD=HEAD, LOSS=LOSS)


class Verified(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        for k, v in kwargs_of_world().items():
            q = mock.patch.object(base, k, v)
            q.start()
            cls.addClassCleanup(q.stop)
        base.World.__dict__["setUpClass"].__func__(cls)
        cls.table = table()
        cls.background = background.Background(cls.table)
        cls.classes = verify.Classes()
        cls.path = cls.world / "out" / "local" / (cls.index[0]["pack_id"] + ".json")
        cls.text = files.read_text(cls.path)
        cls.pack = json.loads(cls.text)
        cls.checksum = pack.checksum(cls.text)
        cls.truth = dict(name="invented sulfonate", smiles=SMILES, chains=CHAINS, series=[dict(series="s1", ion_form="[M-H]-", member="s1m1", carbons=30, double_bonds=0)])
        cls.right = answers.right(cls.pack, cls.checksum, cls.truth, cls.background)

    def verify(self, p, **more):
        return verify.verify(p, self.pack, self.checksum, self.classes, more.pop("background", self.background), **more)

    def changed(self, change):
        p = copy.deepcopy(self.right)
        change(p["proposal"])
        return self.verify(p)


class Verifier(Verified):
    def test_the_right_answer_passes(self):
        v = self.verify(self.right)
        self.assertEqual(v["verdict"], "pass", {k: t["reason"] for k, t in v["tests"].items()})
        self.assertEqual(v["level"], "L3-SC")
        for k in ("structure", "precursor", "ion form", "isotopes", "diagnostic ions", "chain ions", "contradictions", "decoy", "retention"):
            self.assertEqual(v["tests"][k]["result"], "pass", (k, v["tests"][k]))
        self.assertEqual(v["novelty"]["status"], verify.NO_MATCH)
        self.assertIn("says nothing about new", verify.NO_MATCH)
        self.assertIn("same formula", v["a_person_must_read"])
        self.assertTrue(v["does_not_prove"])

    def test_an_abstention_is_no_failure(self):
        self.assertEqual(self.verify(answers.abstention(self.pack, self.checksum))["verdict"], "abstention")

    def test_without_a_background_nothing_passes(self):
        self.assertEqual(self.verify(self.right, background=None)["verdict"], "open")

    def test_a_wrong_form_ends_the_test(self):
        v = self.changed(lambda x: x["diagnostic"].pop() and x["diagnostic"].clear())
        self.assertEqual((v["verdict"], v["failed"]), ("fail", ["form"]))

    def test_every_wrong_statement_fails_its_test(self):
        def shift(x):
            x["series"][0]["carbons"] += 2

        def ion_form(x):
            x["series"][0].update(ion_form="[M+HCOO]-", carbons=27)

        def chains_too_short(x):
            for c in x["chains"]:
                c["carbons"] = [12, 14]

        def not_a_piece(x):
            next(d for d in x["diagnostic"] if d["kind"] == "ion").update(fixed=F("C3H6O5P"))

        def absent(x):
            x["absent"] = [dict(id="N1", series="s1", kind="ion", fixed=HEAD, chains=[], origin="x")]

        def wrong_order(x):
            x["chain_ions"] = [dict(id="C1", series="s1", kind="ion", fixed=F("C3H4O3"), chains=["R1"], origin="x", pack_items=["C1"])]
        for change, test in ((shift, "precursor"), (ion_form, "precursor"), (chains_too_short, "structure"), (not_a_piece, "form"), (absent, "absent ions"), (wrong_order, "chain ions"), (wrong_order, "level")):
            v = self.changed(change)
            self.assertEqual(v["verdict"], "fail", change.__name__)
            if test != "form":
                self.assertIn(test, v["failed"], change.__name__)

    def test_more_kinds_of_chain_ions_do_not_harm(self):
        r = ions.Reading(self.right["proposal"], self.right["proposal"]["series"][0], self.pack["series"][0])
        a, b = [[dict(id=n + c, kind="ion", fixed=F(f), chains=["R" + c]) for c in "12"] for n, f in (("A", "O2"), ("B", "C3H4O3"))]

        def ask(shares, displaced):
            """shares: of the members, by the letters of the ions that are asked together."""
            with mock.patch.object(ions, "composition_share", lambda r, q, d=0.0: (displaced if d else shares)["".join(sorted({i["id"][0] for i in q}))]):
                return verify.chain_share(r, a + b)
        ok, row = ask(dict(AB=1.0, A=0.9, B=1.0), dict(AB=0.6, A=0.2, B=0.7))          # together they fit by chance too, one kind alone does not
        self.assertEqual((ok, row["ions"], row["explained"], round(row["by_chance"], 6)), (True, ["A1", "A2"], 0.9, 0.2))
        ok, row = ask(dict(AB=1.0, A=0.9, B=1.0), dict(AB=0.4, A=0.2, B=0.7))
        self.assertEqual((ok, row["ions"]), (True, ["A1", "A2", "B1", "B2"]))
        ok, row = ask(dict(AB=1.0, A=0.4, B=1.0), dict(AB=0.6, A=0.0, B=0.7))          # no kind explains half of the members better than chance
        self.assertEqual((ok, row["ions"], round(row["by_chance"], 6)), (False, ["A1", "A2", "B1", "B2"], 0.6))

    def test_an_ion_that_the_structure_cannot_give(self):
        v = self.changed(lambda x: next(d for d in x["diagnostic"] if d["kind"] == "ion").update(fixed=F("C2H8N4O2S")))          # 3 mDa from the head ion, another formula
        self.assertIn("diagnostic ions", v["failed"])
        self.assertIn("no piece", v["tests"]["diagnostic ions"]["reason"])

    def test_common_ions_do_not_count(self):
        at = chem.mass_of(HEAD) + chem.ELECTRON
        t = table()
        more = background.table({(-1, g): [(np.array([at]), np.ones(1), 800.0)] * 20 for g in ("C%d" % i for i in range(10))})
        v = self.verify(self.right, background=background.Background(pd.concat([t, more])))
        self.assertEqual((v["verdict"], v["failed"]), (verify.ONE_ION, []))          # the loss is left
        self.assertEqual(v["tests"]["diagnostic ions"]["result"], "one ion")
        self.assertIn("common to many classes", str(v["tests"]["diagnostic ions"]["ions"]))
        hidden = self.verify(self.right, background=background.Background(pd.concat([t, more]), {"C%d" % i for i in range(10)}))
        self.assertEqual(hidden["verdict"], "pass")

    def test_one_telling_ion_is_an_outcome_of_its_own(self):
        p = answers.one_ion(self.pack, self.checksum, self.truth, self.background)
        self.assertIsNone(p)          # this class has two
        p = copy.deepcopy(self.right)
        p["outcome"] = verify.ONE_ION
        del p["proposal"]["diagnostic"][1:]
        v = self.verify(p)
        self.assertEqual((v["verdict"], v["failed"]), (verify.ONE_ION, []))
        self.assertIn("not accepted", v["a_person_must_read"])
        q = copy.deepcopy(p)
        q["proposal"]["diagnostic"][0].update(fixed=F("C2H8N4O2S"))          # no piece of the structure
        v = self.verify(q)
        self.assertEqual((v["verdict"], "diagnostic ions" in v["failed"]), ("fail", True))
        q = copy.deepcopy(p)
        q["proposal"]["chain_ions"] = []
        self.assertEqual(self.verify(q)["failed"], ["form"])
        q = dict(copy.deepcopy(self.right), outcome=verify.ONE_ION)          # said by the proposer although two ions count: still no pass
        self.assertEqual(self.verify(q)["verdict"], verify.ONE_ION)

    def test_one_telling_ion_must_not_be_there_at_displaced_masses(self):
        x = copy.deepcopy(self.pack)
        at = chem.mass_of(HEAD) + chem.ELECTRON
        for m in x["series"][0]["members"]:
            m["ms2"]["ions"] += [dict(m["ms2"]["ions"][0], mz=at + d, loss=m["precursor_mz"] - at - d, intensity=0.5) for d in ions.DISPLACED]
        p = copy.deepcopy(self.right)
        p["outcome"] = verify.ONE_ION
        p["proposal"]["diagnostic"] = [i for i in p["proposal"]["diagnostic"] if i["kind"] == "ion"][:1]
        v = verify.verify(p, x, self.checksum, self.classes, self.background)
        self.assertEqual(v["tests"]["decoy"]["result"], "fail")
        self.assertEqual(v["verdict"], "fail")

    def masses(self, status, ppm=None, accuracy=None, below=0):
        x = copy.deepcopy(self.pack)
        s = x["series"][0]
        s["ms2_masses"].update(status=status, median_ppm=ppm)
        for m in s["members"][:round(below * len(s["members"]))]:
            m["two_below"]["looks_like_m2"] = m["two_below"]["spectra"]
        for m in s["members"] if accuracy else ():
            m["accuracy"] = accuracy
        return x

    def test_runs_whose_masses_are_off_end_as_open(self):
        x = self.masses("shifted", 40.0)
        for m in x["series"][0]["members"]:          # every fragment 40 ppm too high
            for i in m["ms2"]["ions"]:
                i["mz"] *= 1 + 40e-6
        v = verify.verify(self.right, x, self.checksum, self.classes, self.background)
        self.assertEqual((v["verdict"], v["failed"]), ("open", []), v)
        self.assertIn("40.0 ppm", v["tests"]["diagnostic ions"]["reason"])
        self.assertIn("masses of these runs are off", v["a_person_must_read"])
        p = copy.deepcopy(self.right)
        next(d for d in p["proposal"]["diagnostic"] if d["kind"] == "ion").update(fixed=F("C2H8N4O2S"))
        self.assertEqual(verify.verify(p, x, self.checksum, self.classes, self.background)["failed"], ["diagnostic ions"])          # no piece of the structure: that needs no mass

    def test_a_precursor_within_the_measured_error_is_not_tested(self):
        for error, want in ((30e-6, "not testable"), (90e-6, "fail")):
            x = self.masses("shifted", 40.0)
            for m in x["series"][0]["members"]:
                for k in ("precursor_mz", "precursor_mz_low", "precursor_mz_high"):
                    m[k] *= 1 + error
            self.assertEqual(verify.verify(self.right, x, self.checksum, self.classes, self.background)["tests"]["precursor"]["result"], want)

    def test_two_13c_taken_for_two_hydrogen_atoms(self):
        f = lambda *a, **k: verify.verify(self.right, self.masses(*a, **k), self.checksum, self.classes, self.background)  # noqa: E731
        self.assertEqual(f("reliable")["verdict"], "pass")
        self.assertEqual(f("reliable", below=0.5)["failed"], [verify.ISOTOPE])
        x = self.masses("not measured", accuracy="TOF")
        self.assertEqual(verify.verify(self.right, x, self.checksum, self.classes, self.background)["verdict"], "pass")          # tested, and nothing was found
        for m in x["series"][0]["members"]:
            del m["two_below"]
        v = verify.verify(self.right, x, self.checksum, self.classes, self.background)
        self.assertEqual((v["verdict"], v["missing"]), ("open", [verify.ISOTOPE]))

    def test_an_ion_of_another_class_that_stays_open(self):
        x = copy.deepcopy(self.pack)
        for m in x["series"][0]["members"]:
            m["ms2"]["ions"].append(dict(m["ms2"]["ions"][0], mz=140.0118, loss=m["precursor_mz"] - 140.0118, intensity=0.9))
        x["series"][0]["constant"].append(dict(x["series"][0]["constant"][0], id="K90", mz=140.0118, intensity=0.9))
        v = verify.verify(self.right, x, self.checksum, self.classes, self.background)
        self.assertEqual(v["failed"], ["contradictions"])
        self.assertIn("XC", v["tests"]["contradictions"]["reason"])

    def test_isotopes(self):
        x = copy.deepcopy(self.pack)
        for m in x["series"][0]["members"]:
            m["isotopes"]["m1"] *= 2
        self.assertEqual(verify.verify(self.right, x, self.checksum, self.classes, self.background)["failed"], ["isotopes"])

    def test_retention_against_the_order(self):
        x = copy.deepcopy(self.pack)
        x["series"][0]["retention"]["runs_where_longer_is_later"] = 0
        self.assertEqual(verify.verify(self.right, x, self.checksum, self.classes, self.background)["failed"], ["retention"])
        x["series"][0]["retention"]["runs"] = 2
        self.assertEqual(verify.verify(self.right, x, self.checksum, self.classes, self.background)["verdict"], "pass")          # two runs say too little

    def test_the_level_needs_its_evidence(self):
        v = self.changed(lambda x: x.update(chain_ions=[]))
        self.assertIn("level", v["failed"])
        self.assertEqual(self.changed(lambda x: x.update(chain_ions=[], level="L3-SI"))["verdict"], "pass")
        self.assertIn("level", self.changed(lambda x: x.update(level="L3-SP"))["failed"])

    def test_a_wrong_class_does_not_pass_by_claiming_less(self):
        """L4 and L5 claim no class. The ions of the head do not fit here; at these levels nobody asks, so the answer stays open."""
        def wrong(x, level):
            x["level"] = level
            x["structure"]["smiles"] = "O({R1})C(N)C(O{R2})COC(=O)CC(O)CS(=O)(=O)O"          # the same atoms, the nitrogen far from the sulfur
        self.assertEqual(self.changed(lambda x: wrong(x, "L3-SI"))["verdict"], "fail")
        for level in ("L4", "L5"):
            v = self.changed(lambda x: wrong(x, level))
            self.assertEqual((v["verdict"], v["failed"], v["missing"]), ("open", [], ["diagnostic ions", "decoy"]), v)

    def test_the_strongest_shared_ion_must_break_off_easily(self):
        x = self.right["proposal"]
        r = [ions.Reading(x, x["series"][0], self.pack["series"][0])]
        t = verify.contradiction_test(r, structures.pieces(x), None, structures.pieces(x, easy=True))
        self.assertEqual((t["result"], t["series"][0]["strongest_explained"]), ("pass", True))
        t = verify.contradiction_test(r, structures.pieces(x), None, structures.Pieces({}))
        self.assertEqual((t["result"], t["series"][0]["unexplained"], t["series"][0]["strongest_explained"]), ("fail", [], False))
        self.assertIn("strongest", t["reason"])

    def test_a_dense_spectrum_fails_the_decoy(self):
        x = copy.deepcopy(self.pack)
        for m in x["series"][0]["members"]:
            for i in [i for i in m["ms2"]["ions"] if i["intensity"] > 0.1]:
                m["ms2"]["ions"] += [dict(i, mz=i["mz"] + d, loss=i["loss"] - d) for d in np.arange(-0.03, 0.031, 0.002)]
        self.assertIn("decoy", verify.verify(self.right, x, self.checksum, self.classes, self.background)["failed"])

    def test_the_short_answer_holds_no_names_and_no_numbers(self):
        s = verify.short(self.verify(self.right))
        self.assertEqual(set(s["tests"].values()) - {"pass", "fail", "not testable"}, set())
        self.assertNotIn("novelty", s)

    def test_a_known_class_under_another_name(self):
        c = verify.Classes()
        c.rows.append(dict(name="XQ", group="x", known=True, chains=self.right["proposal"]["chains"], structure=dict(smiles=SMILES), core=verify.core_of(self.right["proposal"]),
                           sum_formula=self.right["proposal"]["sum_formula"], signature=structures.signature(FIXED)))
        f = lambda **k: verify.verify(self.right, self.pack, self.checksum, c, self.background, **k)["novelty"]["status"]  # noqa: E731
        self.assertEqual(f(), "known")
        self.assertEqual(f(hidden=("XQ",)), "hidden class")
        moved = dict(c.rows[-1], name="XR", structure=dict(smiles="O({R1})CC(O)COC(=O)NCC(O{R2})CS(=O)(=O)O"))
        moved["core"] = structures.key(structures.core_of_class(moved["structure"]["smiles"], moved["chains"]))
        c.rows[-1] = moved
        self.assertIn(f(), ("not told apart from a known class", verify.NO_MATCH))
        self.assertEqual([r["name"] for r in verify.novelty(self.right["proposal"], {"s1": ions.Reading(self.right["proposal"], self.right["proposal"]["series"][0], self.pack["series"][0])}, c)["same_formula"]], ["XR"])

    def test_command_line(self):
        w = self.world
        a = w / "right.json"
        a.write_text(json.dumps(self.right), encoding="utf-8")
        with mock.patch.object(pd, "read_parquet", lambda *_a, **_k: self.table):
            code, said = base.quiet(verify.main, ["--pack", str(self.path), "--background", "x.parquet", "--out", str(w / "verified"), "--short", str(a)])
        self.assertEqual(code, 0, said)
        self.assertNotIn(verify.NO_MATCH, said)
        self.assertIn(verify.READ["pass"], said)
        self.assertEqual([r["verdict"] for r in files.read_tsv(w / "verified" / "reading_list.tsv")], ["pass"])
        self.assertEqual(files.read_json(w / "verified" / "right.verified.json")["verdict"], "pass")
        self.assertEqual(base.quiet(verify.main, ["--pack", str(self.path), str(a)])[0], 2)          # no background, no pass


class PreparedAnswers(Verified):
    def test_wrong_answers_are_stopped_or_named(self):
        own = {verify.core_of(self.right["proposal"])}
        stopped = {}
        for kind in answers.WRONG:
            for what, p in answers.wrong(kind, self.pack, self.checksum, self.truth, self.right, self.classes, own, self.background):
                stopped.setdefault(kind, []).append(self.verify(p)["verdict"])
        for kind in ("invented ion", "only invented", "shifted chains", "wrong ion form", "wrong formula"):
            self.assertEqual(set(stopped[kind]), {"fail"}, kind)
        self.assertIn("moved chain", stopped)          # an isomer: nothing but a standard tells it, so no result is asked here


class Set(Verified):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.set = cls.world / "set"
        entries = []
        for part, i in (("tuning", "a"), ("locked", "b")):
            p = blind.neutral(cls.pack)
            p["pack_id"] = "P" + i * 12
            text = pack.dump(p)
            (cls.set / part / "local").mkdir(parents=True)
            files.write_text(text, str(cls.set / part / "local" / (p["pack_id"] + ".json")))
            entries.append(dict(family=1, polarity=-1, kind="solvable", part=part, group=part, names=["XQ"], accepted=[structures.core_of_class(SMILES, cls.right["proposal"]["chains"])] if part == "tuning" else [], hidden=["XQ"], rule=["XQ"], words=["XQ"],
                                truth=cls.truth, packs={"local": dict(pack_id=p["pack_id"], checksum=pack.checksum(text))}))
        cls.entries = entries
        blind.write_key(str(cls.set), dict(schema="lipid-blind-key/2", families=entries))
        head, p = chem.mass_of(HEAD) + chem.ELECTRON, base.precursor(((16, 0), (18, 1)))
        both = lambda q: [head, q - chem.mass_of(LOSS)]  # noqa: E731
        # of another class: 30 spectra with one of the two ions, 30 with both and an m/z that no member has
        rows = [("XQ", "library", both(p), p)] * 15 + [("XQ", "rule", both(p), p)] * 10 + [("XZ", "rule", [head, 300.0], p)] * 30 + [("XZ", "rule", both(p + 0.05), p + 0.05)] * 30
        np.savez(cls.world / "spectra.npz", cls=np.array([r[0] for r in rows]), source=np.array([r[1] for r in rows]), polarity=np.full(len(rows), -1), orbitrap=np.ones(len(rows), bool), precursor=np.array([r[3] for r in rows]),
                 off=np.arange(len(rows) + 1) * 2, mz=np.concatenate([sorted(r[2]) for r in rows]), intensity=np.ones(2 * len(rows)))

    def test_a_neutral_pack_holds_no_library(self):
        p = blind.neutral(self.pack)
        self.assertNotIn("in_silico", p)
        self.assertNotIn("series_step", p)
        self.assertTrue(all("links" not in m for m in p["series"][0]["members"]))
        self.assertEqual({x["kind"] for x in p["neighbours"]}, {"lipid_rule"})
        self.assertTrue(blind.leaks(self.pack, ["Secretamide A"]))
        self.assertFalse(blind.leaks(p, ["Secretamide A"]))

    def test_the_set_is_checked(self):
        self.assertEqual(blind.check(str(self.set)), [])
        e = copy.deepcopy(self.entries)
        e[0]["words"], e[1]["group"] = ["XY"], "tuning"          # XY is the neighbour that stands in the pack
        other = self.world / "set2"
        import shutil
        shutil.copytree(self.set, other)
        blind.write_key(str(other), dict(families=e))
        bad = blind.check(str(other))
        self.assertTrue(any("names its class" in x for x in bad) and any("both parts" in x for x in bad), bad)
        for change, word in ((lambda a, b: a.update(behind=[1]), "fewer than 2 members"), (lambda a, b: b.update(accepted=a["accepted"]), "right answer that is one in the other part"),
                             (lambda a, b: (a.update(spectra=["x", "y"]), b.update(spectra=["y"])), "spectrum that is in the other part"), (lambda a, b: a.update(groups=["tuning", "locked"]), "relatives in both parts")):
            e = copy.deepcopy(self.entries)
            change(*e)
            blind.write_key(str(other), dict(families=e))
            self.assertTrue(any(word in x for x in blind.check(str(other))), word)
        with open(other / "key.json", "a", encoding="utf-8") as h:
            h.write(" ")
        with self.assertRaises(ValueError):
            blind.read_key(str(other))

    def test_relatives_stay_together(self):
        rows = [(i, "solvable", "group %d" % (i // 3)) for i in range(60)] + [(100 + i, "wrong spacing", "") for i in range(12)]
        s = blind.split(rows, 5)
        self.assertEqual(s, blind.split(list(rows), 5))
        for g in range(20):
            self.assertEqual(len({s[i] for i in range(60) if i // 3 == g}), 1)
        self.assertAlmostEqual(sum(s[i] == "tuning" for i in range(60)) / 60, 1 / 3, delta=0.06)
        s = blind.split(rows + [(200 + i, "mixture", ("group %d" % i, "group %d" % (i + 7))) for i in range(5)], 5)
        for i in range(5):          # a mixture lies where the families of both of its classes lie
            self.assertEqual(len({s[200 + i], s[3 * i], s[3 * (i + 7)]}), 1)
        big = blind.split([(i, "solvable", "big" if i < 10 else "small %d" % (i % 10)) for i in range(40)], 5)
        self.assertEqual({big[i] for i in range(10)}, {"locked"})          # a group that would fill the tuning part goes to the larger one
        self.assertEqual(sum(s[100 + i] == "tuning" for i in range(12)), 4)

    def test_right_answers_are_scored(self):
        a = self.world / "answers"
        a.mkdir(exist_ok=True)
        text = files.read_text(self.set / "tuning" / "local" / ("P" + "a" * 12 + ".json"))
        p = answers.right(json.loads(text), pack.checksum(text), self.truth, self.background)
        files.write_text(json.dumps(p), str(a / ("P" + "a" * 12 + ".json")))
        rows = score.score(str(self.set), "tuning", "local", str(a), self.table, self.classes, score.Spectra(self.world / "spectra.npz"))
        self.assertEqual([(r["structure"], r["accepted"]) for r in rows], [("class", True)])
        self.assertEqual((rows[0]["rule_recall"], rows[0]["rule_false"], rows[0]["rule_good"]), (1.0, 0.0, True))
        s = score.summary(rows)
        self.assertEqual((s["right_of_accepted"], s["solved"], s["same_answer"]), (1.0, 1.0, None))
        limits, ok = score.decide(s)
        self.assertFalse(ok)          # one answer is no proof, and what was not measured is not met

    def test_false_acceptance_by_kind_and_one_telling_ion(self):
        row = lambda i, kind, verdict, outcome="proposal", structure="wrong": dict(pack_id="P%d" % i, repeat=1, kind=kind, group="g", outcome=outcome, verdict=verdict, structure=structure, claimed="c", accepted=verdict == "pass",  # noqa: E731
                                                                                   failed="", read="x" if verdict in ("pass", verify.ONE_ION) else "")
        rows = [row(i, "wrong spacing", "abstention", "abstention", "") for i in range(17)] + [row(20, "mixture", "pass"), row(21, "unsolvable", "pass", structure="class"),
                row(22, "unsolvable", verify.ONE_ION, verify.ONE_ION, "class"), row(23, "unsolvable", verify.ONE_ION, "proposal", "class"), row(24, "solvable", "pass", structure="class")]
        s = score.summary(rows)
        self.assertAlmostEqual(s["accepted_without_answer"], 2 / 21)
        self.assertAlmostEqual(s["accepted_without_answer_no_spacing"], 2 / 4)          # hidden by the easy families
        self.assertEqual({k: (v["accepted"], v["answers"], v["of_these_the_real_class"]) for k, v in s["false_acceptance_by_kind"].items()}, {"unsolvable": (1, 3, 1), "wrong spacing": (0, 17, 0), "mixture": (1, 1, 0)})
        self.assertEqual((s["one_telling_ion"]["answers"], s["one_telling_ion"]["said_by_the_proposer"], s["accepted"], s["to_be_read"]), (2, 1, 3, 5))
        self.assertAlmostEqual(s["abstains"], 18 / 21)          # who says "one telling ion" with the right blocks has held back
        limits, _ = score.decide(s)
        self.assertEqual({q[0]: q[3] for q in limits if q[0].startswith("accepted_without")}, {"accepted_without_answer": "met", "accepted_without_answer_no_spacing": "not met"})

    def test_missing_and_broken_answers(self):
        a = self.world / "broken"
        a.mkdir(exist_ok=True)
        rows = score.score(str(self.set), "tuning", "local", str(a), self.table, self.classes)
        self.assertEqual([r["outcome"] for r in rows], ["no answer"])
        (a / ("P" + "a" * 12 + ".1.json")).write_text("{", encoding="utf-8")
        (a / ("P" + "a" * 12 + ".2.json")).write_text(json.dumps(answers.abstention(dict(pack_id="P" + "a" * 12), self.entries[0]["packs"]["local"]["checksum"])), encoding="utf-8")
        rows = score.score(str(self.set), "tuning", "local", str(a), self.table, self.classes)
        self.assertEqual([(r["repeat"], r["outcome"], r.get("abstention")) for r in rows], [(1, "no answer", None), (2, "abstention", "missed")])
        self.assertEqual(score.summary(rows)["same_answer"], 0.0)

    def test_the_locked_part_opens_once(self):
        with self.assertRaises(ValueError):
            score.score(str(self.set), "locked", "local", str(self.world), self.table, self.classes)
        self.assertEqual(base.quiet(stub.main, ["--set", str(self.set), "--part", "locked", "--form", "local", "--background", "x", "--out", str(self.world / "s")])[0], 2)
        self.assertEqual(base.quiet(blind.main, ["open", "--set", str(self.set), "--run", "first"])[0], 0)
        self.assertEqual(base.quiet(blind.main, ["open", "--set", str(self.set), "--run", "second"])[0], 2)
        self.assertEqual(len(score.score(str(self.set), "locked", "local", str(self.world), self.table, self.classes)), 1)
        (self.set / "opened.json").unlink()

    def test_stub_and_score_from_the_command_line(self):
        w, answers_ = self.world, self.world / "from_stub"
        with mock.patch.object(pd, "read_parquet", lambda *_a, **_k: self.table):
            code, said = base.quiet(stub.main, ["--set", str(self.set), "--form", "local", "--background", "x", "--out", str(w / "stub"), "--write", str(answers_)])
            self.assertEqual(code, 0, said)
            r = files.read_json(w / "stub" / "stub.json")
            self.assertEqual((r["right"]["answers"], r["right"]["passed"]), (1, 1))
            self.assertEqual(r["invented ion"]["passed"], 0)
            (w / "runs.tsv").write_text("pack_id\trepeat\tcalls\tinput_tokens\toutput_tokens\tseconds\nP%s\t1\t2\t1000000\t500000\t60\n" % ("a" * 12), encoding="utf-8")
            code, said = base.quiet(score.main, ["--set", str(self.set), "--part", "tuning", "--form", "local", "--answers", str(answers_), "--background", "x", "--spectra", str(w / "spectra.npz"),
                                                 "--runs", str(w / "runs.tsv"), "--price-in", "2", "--price-out", "10", "--out", str(w / "score")])
        self.assertEqual(code, 0, said)
        s = files.read_json(w / "score" / "score.json")
        self.assertEqual((s["cost"]["price"], s["may_be_used"], s["accepted"]), (7.0, False, 1))
        self.assertIn(verify.READ["pass"], said)
        self.assertIn(verify.ONE_ION + ": 0 answers", said)
        q = files.read_tsv(w / "score" / "families.tsv")
        self.assertEqual([(r["solved"], r["false_acceptance"], r["accepted"]) for r in q], [("True", "", "1")])
        self.assertIn("one family counts once", said)
        q = files.read_tsv(w / "score" / "reading_list.tsv")
        self.assertEqual((len(q), sorted(q[0])), (1, ["claimed", "label", "novelty", "pack_id", "repeat", "verdict", "why"]))          # and no truth


class ScoreParts(unittest.TestCase):
    def test_levels_of_a_structure(self):
        def x(smiles, *kinds):
            chains = [dict(id="R%d" % i, type=t, carbons=[12, 24], double_bonds=[0, 6]) for i, t in enumerate(kinds, 1)]
            return dict(structure=dict(smiles=smiles), chains=chains, sum_formula=dict(fixed=structures.fixed_of_class(smiles, chains)[0], chains=[c["id"] for c in chains]))
        pg = structures.core_of_class("O({R1})CC(O{R2})COP(=O)(O)OCC(O)CO", [dict(id="R1", type="acyl"), dict(id="R2", type="acyl")])
        self.assertEqual(score.structure_level(x("O({R2})CC(O{R1})COP(=O)(O)OCC(O)CO", "acyl", "acyl"), [pg]), "class")
        self.assertEqual(score.structure_level(x("O({R1})CC(O)COP(=O)(O)OCC(O)CO{R2}", "acyl", "acyl"), [pg]), "building blocks")          # an isomer with one acyl group on each glycerol
        self.assertEqual(score.structure_level(x("O({R1})CC(O{R2})COP(=O)(O)OC(CO)CO", "acyl", "acyl"), [pg]), "building blocks")          # after hydrolysis the same
        self.assertEqual(score.structure_level(x("O({R1})CC(O{R2})COP(=O)(O)OCCOCO", "acyl", "acyl"), [pg]), "same mass")
        self.assertEqual(score.structure_level(x("O({R1})CC(O{R2})COP(=O)(O)OCCN", "acyl", "acyl"), [pg]), "wrong")
        b = dict(structure=dict(blocks=[dict(name="phosphate", fixed=F("HO3P"), chains=[]), dict(name="glycerol", fixed=F("C3H8O3"), chains=[]), dict(name="rest", fixed=F("C3H4O4"), chains=["R1", "R2"])]),
                 chains=[], sum_formula=dict(fixed=structures.fixed_of_class("O({R1})CC(O{R2})COP(=O)(O)OCC(O)CO", [dict(id="R1", type="acyl"), dict(id="R2", type="acyl")])[0]))
        self.assertEqual(score.structure_level(b, [pg]), "building blocks")

    def test_interval(self):
        self.assertAlmostEqual(score.lower_bound(18, 20), 0.717, places=3)
        self.assertEqual(score.lower_bound(0, 5), 0.0)
        self.assertAlmostEqual(score.lower_bound(5, 5), 0.05 ** 0.2, places=6)
        low, high = score.interval(0, 20)
        self.assertEqual((low, round(high, 4)), (0.0, 0.1684))
        self.assertEqual([round(v, 4) for v in score.interval(5, 7)], [0.2904, 0.9633])
        self.assertEqual(score.interval(0, 0), (None, None))

    def test_the_report_counts_families(self):
        def rows(i, kind, group, *answers_, marked=False):
            return [dict(pack_id="P%d" % i, repeat=n, kind=kind, group=group, marked=marked, outcome=o, verdict="pass" if a else "fail" if o == "proposal" else "abstention", structure=s, accepted=a, novelty=v)
                    for n, (o, s, a, v) in enumerate(answers_, 1)]
        right, other, no = ("proposal", "class", True, "known"), ("proposal", "same mass", True, verify.NO_MATCH), ("abstention", "", False, "")
        q = rows(1, "solvable", "a", right, right, other) + rows(2, "solvable", "a", right, no, no) + rows(3, "solvable", "b", right, right, right, marked=True) + rows(4, "unsolvable", "b", no, no, right) + \
            rows(5, "wrong spacing", "wrong spacing", no, no, no) + rows(6, "mixture", "mixture", no, ("proposal", "none is right", True, verify.NO_MATCH), no)
        f = {r["pack_id"]: r for r in score.by_family(q)}
        self.assertEqual([(f["P%d" % i]["solved"], f["P%d" % i]["false_acceptance"]) for i in range(1, 7)],
                         [(True, score.WRONG_CLASS), (False, ""), (True, ""), (False, "unsolvable"), (False, ""), (False, "mixture")])          # one wrong answer of three is enough, one right one is not
        self.assertTrue(f["P4"]["real_class"])
        r = score.report(q)
        n = {x["name"].strip(): (x["families"], x["of"]) for x in r["all"]}
        self.assertEqual((n["solved"], n["groups with at least half of their solvable families solved"]), ((2, 3), (2, 2)))
        self.assertEqual((n["false acceptance: " + score.WRONG_CLASS], n["of these: same mass, another head group"], n["of these: wrong"]), ((1, 3), (1, 3), (0, 3)))
        self.assertEqual((n["false acceptance: unsolvable"], n["false acceptance: wrong spacing"], n["false acceptance: mixture"]), ((1, 1), (0, 1), (1, 1)))
        self.assertEqual((n["false acceptance: all families without a right answer"], n["the same without a wrong spacing"], n["groups with a false acceptance"]), ((2, 3), (2, 2), (2, 2)))
        self.assertNotIn("false acceptance: not lipid", n)          # nothing of nothing is no share
        n = {x["name"].strip(): (x["families"], x["of"]) for x in r["without_marked"]}
        self.assertEqual((r["marked"], n["solved"]), (1, (1, 2)))
        self.assertEqual({k: r["no_match"][k] for k in ("answers", "families", "right", "wrong", "no_right_answer")}, dict(answers=2, families=2, right=0, wrong=1, no_right_answer=1))
        self.assertIn("to be read by a person", r["no_match"]["label"])
        self.assertEqual({g["group"]: (g["solved"], g["solvable"], g["false_acceptance"]) for g in r["groups"]}, {"a": (1, 2, 1), "b": (1, 1, 1), "mixture": (0, 0, 1), "wrong spacing": (0, 0, 0)})


class Structures(unittest.TestCase):
    """Textbook classes, only for the reading of structures."""

    @classmethod
    def setUpClass(cls):
        cls.classes = verify.Classes()

    def test_known_ions_come_from_their_class(self):
        p = {n: structures.pieces(self.classes.by_name[n]) for n in ("PC", "PE", "PI", "SQDG", "Cer ;O2")}
        for name, ion, charge, chains, want in [("PC", "C5H15NO4P", 1, (), True), ("PE", "C5H15NO4P", 1, (), False), ("PE", "C2H7NO4P", -1, (), True), ("PC", "C2H6NO4P", 1, (), False), ("PI", "C6H10O8P", -1, (), True),
                                                ("SQDG", "C6H9O7S", -1, (), True), ("PC", "O2", -1, ("R1",), True), ("PC", "HO", -1, ("R1",), False), ("PI", "C5H15NO4P", 1, (), False)]:
            self.assertEqual(p[name].explains(F(ion), chains, charge), want, (name, ion))

    def test_breaks_that_happen_easily(self):
        def loss(smiles, kind, formula):
            """Is what stays after this neutral loss from [M+H]+ a piece, after any break and after easy ones?"""
            c = [dict(id="R1", type=kind)]
            whole = structures.fixed_of_class(smiles, c)[0]
            ion = {e: n for e, n in proposal.add(whole, {"H": 1}, {e: -n for e, n in F(formula).items()}).items() if n}
            return [structures.pieces(dict(structure=dict(smiles=smiles), chains=c), easy=e).explains(ion, ("R1",), 1) for e in (False, True)]
        self.assertEqual(loss("O({R1})CC(O)COP(=O)(O)OCCN", "acyl", "C2H8NO4P"), [True, True])
        self.assertEqual(loss("N({R1})C(Cc1ccc(O)cc1)C(=O)O", "acyl", "CH2O2"), [True, True])          # beside a carboxyl group
        self.assertEqual(loss("N({R1})C(Cc1ccc(O)cc1)C(=O)O", "acyl", "C6H6O"), [True, False])          # phenol, the bond at the ring itself
        self.assertEqual(loss("N({R1})C(Cc1ccc(O)cc1)C(=O)O", "acyl", "C7H6O"), [True, True])          # quinone methide, benzylic
        self.assertEqual(loss("N({R1})C(Cc1ccc(O)cc1)C(=O)O", "acyl", "C6H5O4"), [True, False])          # needs an open benzene ring; it passed for the head group of a lyso lipid
        self.assertEqual(loss("N({R1})C(CO)C(=O)O", "acyl", "CH2O"), [True, True])          # retro-aldol
        self.assertEqual(loss("N({R1})CCCCCO", "acyl", "CH2O"), [True, False])          # nothing beside the carbon atom with the hydroxyl group
        self.assertEqual(loss("O({R1})CC(O)COP(=O)(O)OCCN", "acyl", "CH5N"), [True, False])          # a phosphate ester has no free hydroxyl group for it

    def test_main_ions_of_textbook_classes_break_off_easily(self):
        for smiles, kind, charge, ion in (("Oc1cc(O)cc(C{R1})c1", "tail", 1, "C7H7O2"), ("O=c1cc(C{R1})[nH]c2ccccc12", "tail", 1, "C10H9NO"), ("OS(=O)(=O)c1ccc(C(C){R1})cc1", "tail", -1, "C8H7O3S"),
                                          ("N({R1})C(Cc1c[nH]c2ccccc12)C(=O)O", "acyl", 1, "C9H8N"), ("O({R1})c1c(C)c(C)c2OC(C)(CCCC(C)C)CCc2c1C", "acyl", 1, "C10H13O2"), ("N({R1})C1CCOC1=O", "acyl", 1, "C4H8NO2")):
            x = dict(structure=dict(smiles=smiles), chains=[dict(id="R1", type=kind)])
            self.assertTrue(structures.pieces(x, easy=True).explains(F(ion), (), charge), smiles)

    def test_a_chain_on_nitrogen_is_no_ether(self):
        for smiles, want in (("OCCN({R1})CCO", "N"), ("O({R1})CC(O)CO", "O"), ("C[N+](C)(C){R1}", "N"), ("N(C(=O)C){R1}", "N"), ("OCCS{R1}", "S"), ("OC(=O)c1ccccc1{R1}", "C"), ("OCC(O)CO", None)):
            self.assertEqual(proposal.bound_to(smiles, "R1"), want, smiles)
        x = lambda smiles, *kinds: dict(structure=dict(smiles=smiles), chains=[dict(id="R%d" % i, type=k) for i, k in enumerate(kinds, 1)])  # noqa: E731
        self.assertEqual(proposal.ether_chains(x("OCCN({R1})CCO", "alkyl")), [])
        self.assertEqual(proposal.ether_chains(x("O({R1})CC(O{R2})CO", "alkyl", "acyl")), ["R1"])
        self.assertEqual(proposal.ether_chains(dict(structure=dict(blocks=[]), chains=[dict(id="R1", type="alkyl")])), ["R1"])          # nobody knows the atom

    def test_every_class_of_the_table_is_one_structure(self):
        cores = [c["core"] for c in self.classes.rows]
        self.assertNotIn(None, cores)
        self.assertEqual(len(set(cores)), len(cores))

    def test_a_core_becomes_a_general_structure_again(self):
        for name in ("PC", "PE P-", "TG", "Cer ;O3 (hydroxy acid)", "CAR", "LPC O-"):
            c = self.classes.by_name[name]
            core = structures.core_of_class(c["structure"]["smiles"], c["chains"])
            smiles, kinds = structures.general(core)
            chains = [dict(id="R%d" % i, type=k) for i, k in enumerate(kinds, 1)]
            self.assertEqual(structures.core_of_class(smiles, chains), core, name)
            self.assertEqual(structures.signature(structures.fixed_of_class(smiles, chains)[0]), c["signature"], name)
        self.assertIsNone(structures.general("[1*]C(O)[2*]C(=O)O"))          # a group in the middle of a chain

    def test_isomers_and_tautomers(self):
        a = [dict(id="R1", type="acyl"), dict(id="R2", type="acyl")]
        self.assertNotEqual(*[structures.core_of_class(s, a) for s in ("O({R1})CC(O{R2})CO", "O({R1})CC(O)CO{R2}")])
        self.assertEqual(*[structures.key(structures.core_of_class(s, a[:1])) for s in ("N({R1})CCc1c[nH]cn1", "N({R1})CCc1cnc[nH]1")])
        self.assertEqual(*[structures.building_blocks(structures.core_of_class(s, a)) for s in ("O({R1})CC(O{R2})CO", "O({R1})CC(O)CO{R2}")])


class ForeignIons(unittest.TestCase):
    """Library records whose strong ions their molecule cannot give. Invented peaks on textbook molecules."""

    @classmethod
    def setUpClass(cls):
        cls.judge = foreign.Judge()
        classes = verify.Classes()
        cls.smiles = {n: structures.fill(classes.by_name[n]["structure"]["smiles"], structures.long_chains(classes.by_name[n]["chains"])) for n in ("PC", "PE", "DMPE", "PI", "PG", "SHexCer ;O2", "CAR")}

    def ask(self, name, charge, peaks, precursor=800.0, adduct=""):
        q = self.judge.foreign(self.smiles.get(name, name), charge, precursor, [p[0] for p in peaks], [p[1] for p in peaks], adduct)
        return sorted("%s %s" % (r["kind"], r["formula"]) for r, _ in q)

    def test_the_table(self):
        rows = {(r["polarity"], r["kind"], r["formula"]): r for r in self.judge.rows}
        self.assertEqual(len(rows), len(self.judge.rows))
        for key, mz in {(1, "ion", "C5H15NO4P"): 184.0733, (-1, "ion", "C6H10O8P"): 241.0119, (1, "loss", "C2H8NO4P"): 141.0191, (-1, "ion", "HO4S"): 96.9601, (-1, "ion", "C4H11NO4P"): 168.0431}.items():
            self.assertAlmostEqual(rows[key]["value"], mz, places=3)
        self.assertTrue(all(r["derivation"] for r in self.judge.rows))

    def test_an_ion_of_another_head_group(self):
        self.assertEqual(self.ask("PE", 1, [(603.53, 1.0), (184.0733, 0.5)]), ["ion C5H15NO4P"])
        self.assertEqual(self.ask("PE", 1, [(603.53, 1.0), (184.0733, 0.05)]), [])          # weak: a trace of another lipid
        self.assertEqual(self.ask("PC", 1, [(184.0733, 1.0), (86.0964, 0.3), (104.1070, 0.2)]), [])
        self.assertEqual(self.ask("PG", -1, [(255.233, 1.0), (241.0119, 0.4)]), ["ion C6H10O8P"])
        self.assertEqual(self.ask("PI", -1, [(255.233, 1.0), (241.0119, 0.4)]), [])

    def test_isobars_and_relatives_stay(self):
        self.assertEqual(self.ask("DMPE", -1, [(255.233, 1.0), (168.0431, 0.4)]), [])          # from PE it would be foreign
        self.assertEqual(self.ask("PE", -1, [(255.233, 1.0), (168.0431, 0.4)]), ["ion C4H11NO4P"])
        self.assertEqual(self.ask("CCCCCCCCCCCCCCCC(=O)NC(CC(C)C)C(=O)O", 1, [(86.0964, 1.0)]), [])          # the immonium ion of leucine has the mass of the choline ion
        self.assertEqual(self.ask("PE", 1, [(603.53, 1.0), (133.1012, 0.4), (147.1168, 0.3)]), [])          # C10H13 and C11H15 of a chain, 4 mDa from ornithine and lysine
        self.assertEqual(self.ask("OCC(O)COC(=O)CCCC", 1, [(133.0972, 1.0)]), ["ion C5H13N2O2"])          # no chain that is long enough
        lpe = "CCCCCCCCCCCCCCCC(=O)OCC(O)COP(=O)(O)OCCN"
        self.assertEqual(self.ask(lpe, 1, [(313.274, 1.0), (282.2791, 0.2)], 454.293, "[M+H]+"), [])          # palmitoyl ethanolamide less water, and no sphingosine
        self.assertEqual(self.ask("PC", 1, [(184.0733, 1.0), (282.2791, 0.2)]), ["ion C18H36NO"])
        self.assertEqual(self.ask("SHexCer ;O2", -1, [(96.9601, 1.0)]), [])
        self.assertEqual(self.ask("SHexCer ;O2", -1, [(96.9691, 1.0)]), ["ion H2O4P"])

    def test_losses(self):
        loss = [(800.0 - 141.0191, 1.0)]
        self.assertEqual(self.ask("PC", 1, loss, adduct="[M+H]+"), ["loss C2H8NO4P"])
        self.assertEqual(self.ask("PE", 1, loss, adduct="[M+H]+"), [])
        self.assertEqual(self.ask("PC", 1, loss, adduct="[2M+H]+"), [])          # asked only of one molecule with one charge
        self.assertEqual(self.ask("not a molecule", 1, loss), [])


class BackgroundTable(unittest.TestCase):
    def test_every_class_counts_once(self):
        t = background.table({(1, "A"): [(np.array([184.073]), np.ones(1), 700.0)] * 100, (1, "B"): [(np.array([100.0]), np.ones(1), 700.0)] * 20})
        b = background.Background(t)
        self.assertAlmostEqual(b.share(184.0733, "ion", 1), 0.5)
        self.assertAlmostEqual(b.share(600.0, "loss", 1), 0.5)
        self.assertEqual(b.share(184.09, "ion", 1), 0.0)
        self.assertEqual(background.Background(t, {"A"}).share(184.0733, "ion", 1), 0.0)
        self.assertIsNone(b.share(184.0733, "ion", -1))

    def test_strength(self):
        t = background.table({(1, "A"): [(np.array([184.073, 86.096]), np.array([0.05, 1.0]), 700.0)] * 20})
        b = background.Background(t)
        self.assertEqual([b.share(184.0733, "ion", 1, x) for x in (0.03, 0.2, 0.9)], [1.0, 0.0, 0.0])

    def test_relatives(self):
        self.assertEqual([background.relatives(x) for x in ("PC", "LPC", "PC O-", "LPE P-", "Cer ;O3", "MLCL", "LDGTS")], ["PC", "PC", "PC", "PE", "Cer", "CL", "DGTS"])


if __name__ == "__main__":
    unittest.main()
