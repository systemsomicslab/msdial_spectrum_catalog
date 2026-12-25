"""Tests for L3-SI V2: states of every tag, grades and texts, a run, and the arithmetic of the error rates."""

from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_l3si as v1  # noqa: E402

from msdial_spectrum_catalog.l3si.annotate import Rates, annotate, finalize, grade_tag, tag_text  # noqa: E402
from msdial_spectrum_catalog.l3si.evaluate import (ABSENT, NOT_TESTABLE, PRESENT, evaluate, matched_items,  # noqa: E402
                                                   scan_start)
from msdial_spectrum_catalog.l3si.formula import ion_mz, parse_formula  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import RuleFileError, load_rules  # noqa: E402
from msdial_spectrum_catalog.l3si.run import run_pass1  # noqa: E402
from msdial_spectrum_catalog.l3si.sources import UnitSpectrum  # noqa: E402

TOOLS = HERE.parent / "tools" / "ws8_l3si"
HAS_TOOLS = all(importlib.util.find_spec(name) for name in ("numpy", "pandas", "rdkit"))
GRADE = {"min_right": 0.9, "min_known": 20, "units": ["spectrum", "compound"]}


def rule_file(path: Path) -> Path:
    """The two V1 test lists, one single loss and one single ion with an adduct limit."""
    raw = json.loads(v1.rule_file(path).read_text(encoding="utf-8"))
    flat = {"ion_da": 0.01, "loss_da": 0.01, "loss_ppm": 0.0}
    raw["lists"] += [
        {"list_id": "nl.C6H10O5.pos", "tag": "hexose", "name": "neutral loss C6H10O5", "family": "mass", "mode": "pos",
         "rules": [{"items": [["nl", 162.052823]], "r": 0.01, "polarity": "POS"}], "windows": flat,
         "layer": "signal", "motifs": ["hexose", "glycosyl_any"], "info": {"formula": "C6H10O5"}},
        {"list_id": "pi.H2O4P.neg", "tag": "phosphate", "name": "product ion H2O4P", "family": "mass", "mode": "neg",
         "adducts": ["[M-H]-"], "rules": [{"items": [["ion", 96.969619]], "r": 0.01, "polarity": "NEG"}],
         "windows": flat, "layer": "signal", "motifs": ["phosphate"], "info": {"formula": "H2O4P"}}]
    raw.update(rules_version="l3si-rules-v2-test", grade=GRADE,
               motifs={"hexose": {"name": "hexose", "short": "Hexose", "smarts": ["C"]}})
    path.write_text(json.dumps(raw), encoding="utf-8")
    return path


def rate(tag_id, known, source, wrong, n, wrong_compound, compounds, motif="hexose", circular="", split="all"):
    return {"tag_id": tag_id, "motif": motif, "mode": "pos", "set": known, "formula_source": source, "split": split,
            "circular": circular, "wrong": wrong, "wrong_n": n, "wrong_compound": wrong_compound,
            "wrong_compound_n": compounds, "missed": 0.63, "missed_n": 2900}


def rate_file(path: Path, rules, rows) -> Path:
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write(f"# rules_sha256={rules.sha256}\n")
        writer = csv.DictWriter(handle, list(rate("", "", "", 0, 0, 0, 0)), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


class RuleTestCase(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.rules = load_rules(rule_file(self.root / "rules.json"))

    def tearDown(self):
        self.temporary.cleanup()


class StateTest(RuleTestCase):
    def spectrum(self, peaks, precursor=v1.PRECURSOR_MZ, mode="pos", adduct="[M+H]+"):
        return UnitSpectrum(alignment_id=1, precursor_mz=precursor, precursor_type=adduct, mode=mode, peaks=peaks,
                            tier="unassigned", library_formula=None, library_adduct_ok=False)

    def states(self, item, formulas=None, start=None):
        found = evaluate(self.rules, item, "Orbitrap/FT", "msfinder", formulas, start)
        return {key: (value.state, value.reason) for key, value in found.items()}

    def test_a_formula_list_without_a_formula_is_untestable_only_where_it_could_fire(self):
        hexoside = self.spectrum([(v1.AGLYCONE_MZ, 100.0)])
        self.assertEqual(self.states(hexoside)["hexose.pos.t"], (NOT_TESTABLE, "no_formula"))
        self.assertEqual(self.states(hexoside, [v1.Q3G])["hexose.pos.t"], (PRESENT, ""))
        other = self.spectrum([(200.1, 100.0)])
        self.assertEqual(self.states(other)["hexose.pos.t"], (ABSENT, ""))

    def test_adduct_polarity_and_nominal_mass(self):
        sodium = self.states(self.spectrum([(v1.AGLYCONE_MZ, 100.0)], adduct="[M+Na]+"), [v1.Q3G])
        self.assertEqual(sodium["hexose.pos.t"], (NOT_TESTABLE, "adduct"))
        self.assertEqual(sodium["nl.C6H10O5.pos"], (PRESENT, ""))
        self.assertNotIn("pi.H2O4P.neg", sodium)
        nominal = self.states(self.spectrum([(96.0, 50.0), (200.0, 100.0)], mode="neg", adduct="[M-H]-"))
        self.assertEqual(nominal["pi.H2O4P.neg"], (NOT_TESTABLE, "nominal_mass"))
        self.assertNotIn("nl.C6H10O5.pos", nominal)

    def test_an_ion_below_the_lowest_fragment_of_the_unit_is_not_testable(self):
        item = self.spectrum([(200.1, 100.0)], mode="neg", adduct="[M-H]-")
        self.assertEqual(self.states(item, start=50.0)["pi.H2O4P.neg"], (ABSENT, ""))
        self.assertEqual(self.states(item, start=100.0)["pi.H2O4P.neg"], (NOT_TESTABLE, "below_scan_start"))
        self.assertIsNone(scan_start([item] * 10))
        self.assertEqual(scan_start([item] * 200), 200.1)

    def test_matched_items_tell_a_hit_outside_the_instrument_tolerance(self):
        tag = next(item for item in self.rules.lists if item.list_id == "pi.H2O4P.neg")
        for mz, within in ((96.96970, True), (96.96010, False)):   # H2PO4- and HSO4- share a window of 0.01 Da
            item = self.spectrum([(mz, 40.0), (200.1, 100.0)], mode="neg", adduct="[M-H]-")
            result = evaluate(self.rules, item, "Orbitrap/FT", "none", None, None)["pi.H2O4P.neg"]
            self.assertEqual(result.state, PRESENT)
            found = matched_items(self.rules, tag, item, "Orbitrap/FT", result)[0]
            self.assertEqual(found["within_tolerance"], within)
            self.assertEqual(found["relative_intensity"], 0.4)
            self.assertAlmostEqual(found["error_mda"], (mz - 96.969619) * 1000, places=2)


class GradeTest(RuleTestCase):
    def grade(self, rows, tier="", source="library", tag="hexose.pos.t"):
        rates = Rates(rate_file(self.root / "rates.tsv", self.rules, rows), self.rules)
        return grade_tag(rates, GRADE, tag, "hexose", "pos", tier, source)[2:]

    def test_both_units_must_clear_the_line_with_enough_cases(self):
        tag = "hexose.pos.t"
        for numbers, expected in (((0.10, 20, 0.10, 20), ("L3-SI", "above_line")),
                                  ((0.05, 500, 0.27, 80), ("notice", "below_line")),
                                  ((0.11, 500, 0.02, 80), ("notice", "below_line")),
                                  ((0.00, 500, 0.00, 19), ("not_measured", "too_few_known_cases"))):
            self.assertEqual(self.grade([rate(tag, "small", "library", *numbers)], "VS21 strict"), expected)

    def test_an_unidentified_spectrum_takes_the_predicted_small_molecule_numbers(self):
        tag, good, bad = "hexose.pos.t", (0.02, 100, 0.02, 50), (0.4, 100, 0.4, 50)
        self.assertEqual(self.grade([rate(tag, "small", "library", *good)], source="msfinder")[0], "not_measured")
        small = rate(tag, "small", "predicted", *good)
        self.assertEqual(self.grade([small], source="msfinder")[0], "L3-SI")
        self.assertEqual(self.grade([small, rate(tag, "lipid", "predicted", *bad)], source="msfinder"),
                         ("notice", "below_line_for_lipids"))

    def test_a_circular_lipid_number_does_not_count_alone(self):
        tag, good = "hexose.pos.t", (0.0, 100, 0.0, 50)
        lipid = rate(tag, "lipid", "library", *good, circular="PC")
        self.assertEqual(self.grade([lipid], "LBM2"), ("notice", "ion_demanded_by_lipid_rule"))
        self.assertEqual(self.grade([lipid, rate(tag, "small", "library", *good)], "LBM2")[0], "L3-SI")
        self.assertEqual(self.grade([{**lipid, "circular": ""}], "LBM2")[0], "L3-SI")

    def test_text_reads_the_numbers_of_the_table(self):
        row = {key: str(value) for key, value in rate("hexose.pos.t", "small", "library", 0.26, 1124, 0.43, 511).items()}
        self.assertEqual(tag_text(self.rules.lists[0], "Hexose", row),
                         "Hexose tag (wrong 26 % of 1,124 spectra, 43 % per compound, 511 compounds; "
                         "missed 63 % of 2,900)")
        self.assertEqual(tag_text(self.rules.lists[0], "Hexose", None), "Hexose tag (no known cases)")

    def test_rates_of_another_rule_file_are_refused(self):
        path = rate_file(self.root / "rates.tsv", self.rules, [])
        path.write_text(path.read_text(encoding="utf-8").replace("sha256=", "sha256=0"), encoding="utf-8")
        with self.assertRaises(ValueError):
            Rates(path, self.rules)

    def test_a_grade_needs_its_three_settings(self):
        raw = json.loads((self.root / "rules.json").read_text(encoding="utf-8"))
        raw["grade"] = {"min_right": 0.9, "min_known": 20, "units": ["spot"]}
        (self.root / "bad.json").write_text(json.dumps(raw), encoding="utf-8")
        with self.assertRaises(RuleFileError):
            load_rules(self.root / "bad.json")


class AnnotateTest(unittest.TestCase):
    """The unit of the V1 run test, tagged by V2."""

    setUp_v1 = v1.RunTest.setUp
    _write_record = v1.RunTest._write_record

    def setUp(self):
        self.setUp_v1()
        self.v1_rules = self.rules_path
        self.rules_path = rule_file(self.out.parent / "rules-v2.json")
        self.rates_path = rate_file(self.out.parent / "rates.tsv", load_rules(self.rules_path), [
            rate("hexose.pos.t", "small", "library", 0.05, 100, 0.05, 50),
            rate("hexose.pos.t", "small", "predicted", 0.26, 1124, 0.43, 511)])

    def tearDown(self):
        self.temporary.cleanup()

    def rows(self, name):
        with (self.out / "units" / "u1" / name).open(encoding="utf-8") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_every_tag_is_written_with_its_numbers(self):
        self.assertEqual(annotate(self.rules_path, [self.unit], self.runs, [], self.out)[0]["status"], "ok")
        summary = finalize(self.rules_path, self.rates_path, self.out)
        with gzip.open(self.out / "units" / "u1" / "states.tsv.gz", "rt", encoding="utf-8") as handle:
            states = {row["alignment_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual({key: row["hexose.pos.t"] for key, row in states.items()},
                         {"1": "1", "2": "1", "3": "f", "4": "f", "5": "0"})
        self.assertEqual(states["1"]["formula_source"], "msemblator")
        self.assertEqual(states["1"]["pi.H2O4P.neg"], "")
        tags = {(row["alignment_id"], row["tag_id"]): row for row in self.rows("tags.tsv")}
        self.assertEqual({key for key in tags if key[1] == "nl.C6H10O5.pos"},
                         {(str(spot), "nl.C6H10O5.pos") for spot in (1, 2, 3, 4)})
        self.assertEqual(tags["2", "hexose.pos.t"]["grade"], "L3-SI")
        self.assertEqual(tags["1", "hexose.pos.t"]["grade"], "notice")
        self.assertIn("wrong 26 % of 1,124 spectra", tags["1", "hexose.pos.t"]["text"])
        self.assertEqual(tags["5", "pe.t"]["grade"], "not_measured")
        self.assertEqual(tags["5", "pe.t"]["item"], "nl:141.0191;ion:142.0264")
        self.assertEqual(tags["5", "pe.t"]["fdr_background"], "0.0")
        self.assertEqual(summary["totals"]["spectra_with_l3si"], 1)
        with (self.out / "tag_dictionary.tsv").open(encoding="utf-8") as handle:
            dictionary = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["tag_id"] for row in dictionary],
                         ["hexose.pos.t", "pe.t", "pe.t", "nl.C6H10O5.pos", "pi.H2O4P.neg"])
        self.assertEqual(dictionary[0]["small_predicted_wrong_n"], "1124")

    def test_new_rates_need_no_new_pass(self):
        annotate(self.rules_path, [self.unit], self.runs, [], self.out)
        finalize(self.rules_path, self.rates_path, self.out)
        rate_file(self.rates_path, load_rules(self.rules_path),
                  [rate("hexose.pos.t", "small", "predicted", 0.02, 100, 0.02, 50)])
        finalize(self.rules_path, self.rates_path, self.out)
        self.assertEqual(next(row["grade"] for row in self.rows("tags.tsv")
                              if (row["alignment_id"], row["tag_id"]) == ("1", "hexose.pos.t")), "L3-SI")

    def test_each_version_refuses_the_rule_file_of_the_other(self):
        with self.assertRaises(ValueError):
            run_pass1(self.rules_path, [self.unit], self.runs, self.out)
        with self.assertRaises(ValueError):
            annotate(self.v1_rules, [self.unit], self.runs, [], self.out)


class DefinitionTest(unittest.TestCase):
    def setUp(self):
        self.raw = json.loads((TOOLS / "motif-definitions.json").read_text(encoding="utf-8"))

    def test_every_ion_and_every_reference_is_readable(self):
        for name, motif in self.raw["motifs"].items():
            for part in ("f0", "block", "support"):
                for items in motif.get(part, {}).values():
                    for item in items:
                        kind, formula = item.split(":")
                        self.assertIn(kind, ("pi", "nl"))
                        self.assertIsNotNone(parse_formula(formula), (name, item))
            for text in motif["smarts"]:
                self.assertTrue(not text.startswith("@") or text[1:] in self.raw["fragments"])
        for motif in (*self.raw["diagnostic_motifs"].values(), *self.raw["k_gate"]["K_A"]):
            self.assertIn(motif, self.raw["motifs"])

    @unittest.skipUnless(HAS_TOOLS, "needs RDKit, NumPy and pandas")
    def test_structures(self):
        sys.path.insert(0, str(TOOLS))
        from motif_truth import MotifTruth
        truth = MotifTruth()

        def holds(smiles):
            return {motif for motif, found in zip(truth.motifs, truth(smiles)) if found}

        self.assertEqual(holds("OC[C@H]1O[C@@H](Oc2ccccc2)[C@H](O)[C@@H](O)[C@@H]1O"), {"hexose", "glycosyl_any"})
        self.assertEqual(holds("COP(=O)(O)O"), {"phosphate", "p_oxyacid"})
        self.assertEqual(holds("CP(=O)(O)O"), {"p_oxyacid"})
        self.assertEqual(holds("CS(=O)(=O)O"), {"sulfo"})
        self.assertEqual(holds("C[N+](C)(C)CC(O)CC(=O)[O-]"), {"trimethylammonium", "carnitine_backbone"})
        self.assertIsNone(truth("not a structure"))


@unittest.skipUnless(HAS_TOOLS, "needs RDKit, NumPy and pandas")
class RateTest(unittest.TestCase):
    def setUp(self):
        sys.path.insert(0, str(TOOLS))
        import measure_rates
        self.tool = measure_rates

    def test_shares_per_spectrum_and_per_compound(self):
        import numpy as np
        hit = np.array([1.0] * 8 + [0.0] * 2)          # compound 0: 8 spectra, all wrong; 1 and 2: right
        found = self.tool.share(hit, np.array([0] * 8 + [1, 2]))
        self.assertAlmostEqual(found[""], 0.8)
        self.assertAlmostEqual(found["_compound"], 1 / 3)
        self.assertEqual((found["_n"], found["_compound_n"]), (10, 3))
        alone = self.tool.share(hit, np.arange(10))
        self.assertGreater(found["_hi"] - found["_lo"], alone["_hi"] - alone["_lo"])   # repeats carry less

    def test_a_state_that_was_not_testable_is_no_miss(self):
        import numpy as np
        state = np.array([1, 0, -1, -2, -3, 1, 0])
        truth = np.array([True, True, True, True, True, False, False])
        row = self.tool.cell(state, truth, np.arange(7), np.full(7, 10))
        self.assertEqual([row[k] for k in ("TP", "FP", "FN", "TN")], [1, 1, 1, 1])
        self.assertEqual((row["wrong"], row["fpr"], row["missed"]), (0.5, 0.5, 0.5))
        self.assertAlmostEqual(row["below_scan_share"], 1 / 3)
        self.assertAlmostEqual(row["missed_with_below_scan"], 2 / 3)

    def test_a_rarely_tagged_compound_is_no_full_vote(self):
        import numpy as np
        # compound 0 holds the motif, 2 of 2 spectra tagged; compound 1 does not, 1 of 100 tagged
        compound = np.array([0] * 2 + [1] * 100)
        state = np.array([1, 1, 1] + [0] * 99)
        row = self.tool.cell(state, compound == 0, compound, np.full(102, 10))
        self.assertAlmostEqual(row["wrong"], 1 / 3)
        self.assertAlmostEqual(row["wrong_compound"], 0.01 / 1.01)
        self.assertAlmostEqual(row["fpr_compound"], 0.01)
        self.assertEqual((row["right_compounds"], row["wrong_compounds"], row["wrong_compound_n"]), (1, 1, 2))
        # drawn: only the tagged spectra of compound 1 and one other, which stands for 99
        drawn = np.array([0, 1, 2, 3])
        found = self.tool.cell(state[drawn], (compound == 0)[drawn], compound[drawn], np.full(4, 10),
                               np.array([1.0, 1.0, 1.0, 99.0]), np.array([2, 2, 100, 100]))
        self.assertAlmostEqual(found["wrong_compound"], row["wrong_compound"])
        self.assertAlmostEqual(found["fpr_compound"], row["fpr_compound"])

    def test_the_interval_of_the_compound_share(self):
        import numpy as np
        compound = np.repeat(np.arange(60), 5)
        tagged = np.ones(300, bool)
        size = np.full(300, 5)
        mixed = self.tool.wrong_per_compound(tagged, compound >= 12, compound, size)
        self.assertAlmostEqual(mixed["wrong_compound"], 0.2)
        self.assertTrue(0.08 < mixed["wrong_compound_lo"] < 0.14 and 0.26 < mixed["wrong_compound_hi"] < 0.33)
        none = self.tool.wrong_per_compound(tagged, compound >= 0, compound, size)
        self.assertEqual((none["wrong_compound"], none["wrong_compound_lo"]), (0.0, 0.0))
        self.assertAlmostEqual(none["wrong_compound_hi"], self.tool.wilson(0.0, 60)[1])
        self.assertEqual(self.tool.wrong_per_compound(~tagged, compound >= 0, compound, size), {})

    def test_a_union_counts_only_spectra_that_every_member_takes(self):
        import numpy as np
        members = np.array([[1, 0, 1, -3, -3, 0], [0, 0, -1, 0, -3, -2]])
        self.assertEqual(self.tool.union_state(members).tolist(), [1, 0, -1, 0, -3, -2])

    def test_drawn_spectra_are_weighted_back(self):
        import numpy as np
        hit, weight = np.array([1.0, 0.0]), np.array([9.0, 1.0])
        self.assertAlmostEqual(self.tool.share(hit, np.array([0, 1]), weight)[""], 0.9)

    def test_a_drawn_compound_keeps_the_weight_of_its_undrawn_spectra(self):
        import numpy as np
        # compound 0: 10 spectra, one drawn with probability 0.1, wrong; compounds 1 and 2: one spectrum each, right
        found = self.tool.share(np.array([1.0, 0.0, 0.0]), np.arange(3), np.array([10.0, 1.0, 1.0]),
                                np.array([10, 1, 1]))
        self.assertAlmostEqual(found[""], 10 / 12)
        self.assertAlmostEqual(found["_compound"], 1 / 3)

    def test_ions_that_a_lipid_rule_demands_are_found(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "rules.tsv"
            path.write_text("# comment\nlbm_class\tion_mode\tadducts\titem_kind\treference\texact_mass\trole\n"
                            "PC\tPositive\t[M+H]+\tion\t-\t184.0733\trequired\n"
                            "PE/LPE (x)\tPositive\t[M+H]+\tion\t-\t184.0733\texclusion\n", encoding="utf-8")
            rules = self.tool.ClassRules(path)
        ion = [("ion", ion_mz(parse_formula("C5H15NO4P"), "pos"))]
        self.assertEqual(rules.used(ion, "pos", "demanded"), {"PC"})
        self.assertEqual(rules.used(ion, "pos", "excluded"), {"PE", "LPE"})
        self.assertEqual(rules.used(ion, "neg", "demanded"), set())


if __name__ == "__main__":
    unittest.main()
