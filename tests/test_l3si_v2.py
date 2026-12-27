"""Tests for L3-SI V2: states of every tag, grades and texts, a run, and the arithmetic of the error rates."""

from __future__ import annotations

import csv
import dataclasses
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

from msdial_spectrum_catalog.l3si.annotate import (ANNOTATOR_VERSION, Rates, annotate, ce_bin,  # noqa: E402
                                                   finalize, formula_elements, grade_tag, rates_at, tag_text)
from msdial_spectrum_catalog.l3si.evaluate import (ABSENT, NOT_TESTABLE, PRESENT, evaluate, matched_items,  # noqa: E402
                                                   scan_start)
from msdial_spectrum_catalog.l3si.formula import ion_mz, parse_formula  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import RuleFileError, load_rules  # noqa: E402
from msdial_spectrum_catalog.l3si.run import gather_formulas, run_pass1, split_done  # noqa: E402
from msdial_spectrum_catalog.l3si.sources import UnitSpectrum  # noqa: E402

TOOLS = HERE.parent / "tools" / "ws8_l3si"
HAS_TOOLS = all(importlib.util.find_spec(name) for name in ("numpy", "pandas", "rdkit"))
GRADE = {"min_right": 0.9, "min_known": 30, "min_compounds": 10, "min_splits": 0.5}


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


def rate(tag_id, known, source, wrong, n, result="yes", at=("any", 0, ""), motif="hexose", circular="", split="all",
         by_class=""):
    return {"tag_id": tag_id, "motif": motif, "mode": "pos", "set": known, "formula_source": source, "split": split,
            "circular": circular, "wrong": wrong, "wrong_n": n, "wrong_compound": wrong, "wrong_compound_n": 50,
            "missed": 0.63, "missed_n": 2900, "ce_condition": at[0], "ce_min": at[1], "ce_max": at[2],
            "ce_result": result, "range_right_by_class": by_class}


def rate_file(path: Path, rules, rows) -> Path:
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write(f"# rules_sha256={rules.sha256}\n")
        writer = csv.DictWriter(handle, list(rate("", "", "", 0, 0)), delimiter="\t", lineterminator="\n")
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
    def grade(self, rows, tier="", source="library", ce=30.0, tclass="Orbitrap/FT"):
        rates = Rates(rate_file(self.root / "rates.tsv", self.rules, rows), self.rules)
        return grade_tag(rates, GRADE, "hexose.pos.t", "hexose", "pos", tier, source, ce, tclass)[2:]

    def small(self, *args, source="library", **more):
        return rate("hexose.pos.t", "small", source, *args, **more)

    def test_the_name_needs_a_condition_that_passed_and_an_energy_inside_it(self):
        above = (">= 40", 40, "")
        for row, ce, expected in (
                (self.small(0.05, 500), 30.0, ("L3-SI", "above_line")),
                (self.small(0.30, 500, at=above), 40.0, ("L3-SI", "above_line")),
                (self.small(0.30, 500, at=above), 39.9, ("notice", "outside_ce_condition")),
                (self.small(0.05, 500, at=("<= 25", 0, 25)), 30.0, ("notice", "outside_ce_condition")),
                (self.small(0.05, 500), None, ("notice", "no_ce")),
                (self.small(0.05, 500, "no"), 30.0, ("notice", "below_line")),
                (self.small(0.05, 500, "unstable"), 30.0, ("notice", "unstable_ce_condition")),
                (self.small(0.00, 500, "few"), 30.0, ("not_measured", "too_few_known_cases")),
                (self.small(0.00, 29), 30.0, ("not_measured", "too_few_known_cases"))):
            self.assertEqual(self.grade([row], "VS21 strict", ce=ce), expected)

    def test_a_tag_that_fails_on_the_instrument_class_gets_no_name_there(self):
        row = self.small(0.05, 500, by_class="Orbitrap/FT=0.9700/400;QTOF-type=0.7700/62;other=0.5000/8")
        for tclass, expected in (("Orbitrap/FT", "L3-SI"), ("QTOF-type", "notice"), ("other", "L3-SI")):
            self.assertEqual(self.grade([row], "VS21 strict", tclass=tclass)[0], expected)

    def test_an_unidentified_spectrum_takes_the_predicted_small_molecule_numbers(self):
        self.assertEqual(self.grade([self.small(0.02, 100)], source="msfinder")[0], "not_measured")
        small = self.small(0.02, 100, source="predicted")
        self.assertEqual(self.grade([small], source="msfinder")[0], "L3-SI")
        lipid = rate("hexose.pos.t", "lipid", "predicted", 0.4, 100, "no")
        self.assertEqual(self.grade([small, lipid], source="msfinder"), ("notice", "below_line_for_lipids"))
        self.assertEqual(self.grade([small, {**lipid, "ce_result": "few"}], source="msfinder")[0], "L3-SI")

    def test_a_circular_lipid_number_does_not_count_alone(self):
        lipid = rate("hexose.pos.t", "lipid", "library", 0.0, 100, circular="PC")
        self.assertEqual(self.grade([lipid], "LBM2"), ("notice", "ion_demanded_by_lipid_rule"))
        self.assertEqual(self.grade([lipid, self.small(0.0, 100)], "LBM2")[0], "L3-SI")
        self.assertEqual(self.grade([{**lipid, "circular": ""}], "LBM2")[0], "L3-SI")

    def test_the_numbers_beside_a_tag_are_those_of_its_energy(self):
        self.assertEqual([ce_bin(ce) for ce in (None, 7, 20, 20.1, 50, 80)],
                         ["", "<= 20", "<= 20", "20-30", "40-50", "> 50"])
        rows = [self.small(0.05, 500), self.small(0.18, 40, split="ce=30-40"), self.small(0.5, 8, split="ce=20-30")]
        rates = Rates(rate_file(self.root / "rates.tsv", self.rules, rows), self.rules)
        whole = rates.get("hexose.pos.t", "hexose", "pos", "small", "library")
        for ce, wrong, scope in ((35.0, "0.18", "30-40"), (25.0, "0.05", "all"), (None, "0.05", "all")):
            near, found = rates_at(rates, whole, ce, GRADE)
            self.assertEqual((near["wrong"], found), (wrong, scope))

    def test_text_reads_the_numbers_of_the_table(self):
        row = {key: str(value) for key, value in self.small(0.26, 1124).items()}
        self.assertEqual(tag_text(self.rules.lists[0], "Hexose", row, "30-40", ">= 40"),
                         "Hexose tag (CE 30-40: wrong 26 % of 1,124 spectra, 26 % of 50 compounds; "
                         "missed 63 % of 2,900; "
                         "right at CE >= 40)")
        self.assertIn("(all CE: wrong", tag_text(self.rules.lists[0], "Hexose", row))
        self.assertEqual(tag_text(self.rules.lists[0], "Hexose", None), "Hexose tag (no known cases)")

    def test_rates_of_another_rule_file_are_refused(self):
        path = rate_file(self.root / "rates.tsv", self.rules, [])
        path.write_text(path.read_text(encoding="utf-8").replace("sha256=", "sha256=0"), encoding="utf-8")
        with self.assertRaises(ValueError):
            Rates(path, self.rules)

    def test_the_name_can_also_ask_for_the_line_per_compound(self):
        path = rate_file(self.root / "rates.tsv", self.rules, [rate("hexose.pos.t", "small", "library", 0.05, 200)])
        lines = path.read_text(encoding="utf-8").splitlines()
        lines[1:] = [lines[1] + "\tboth_ce_result", lines[2] + "\tno"]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        case = (GRADE, "hexose.pos.t", "hexose", "pos", "VS21 strict", "library", 30.0, "QTOF-type")
        self.assertEqual(grade_tag(Rates(path, self.rules), *case)[2:], ("L3-SI", "above_line"))
        both = dataclasses.replace(self.rules, grade={**GRADE, "by_compound": True})
        self.assertEqual(grade_tag(Rates(path, both), *case)[2:], ("notice", "below_line"))

    def test_the_name_is_withheld_from_a_group_of_the_rule_file(self):
        rows = [self.small(0.05, 500, source=source) for source in ("library", "predicted")]
        rates = Rates(rate_file(self.root / "rates.tsv", self.rules, rows), self.rules)
        halogen = {"reason": "halogen", "note": "n", "elements": ["F", "Cl", "Br", "I"],
                   "formula_sources": ["predicted"]}
        motif = {"reason": "chance", "note": "n", "motifs": ["hexose"], "modes": ["pos"]}

        def grade(entries, source="msfinder", elements="C H O", ce=30.0, mode="pos"):
            return grade_tag(rates, {**GRADE, "withheld": entries}, "hexose.pos.t", "hexose", mode, "", source, ce,
                             "Orbitrap/FT", source, elements)[2:]

        named = ("L3-SI", "above_line")
        self.assertEqual(grade([halogen]), named)
        self.assertEqual(grade([halogen], elements="C H O Cl"), ("notice", "halogen"))
        self.assertEqual(grade([halogen], elements="C H Si"), named)                   # Si is not I
        self.assertEqual(grade([halogen], "library", "C H O Cl"), named)               # another formula source
        self.assertEqual(grade([halogen], elements="C H O Cl", ce=None), ("notice", "no_ce"))   # only names are taken
        self.assertEqual(grade([halogen, motif]), ("notice", "chance"))
        self.assertEqual(grade([motif], "library"), ("notice", "chance"))
        self.assertEqual(grade([{**motif, "modes": ["neg"]}]), named)
        self.assertEqual(grade([{**motif, "motifs": ["phosphate"]}]), named)
        self.assertEqual(grade([{**motif, "elements": ["P"]}]), named)                 # all conditions must hold
        self.assertEqual(grade([]), named)

    def test_a_group_without_a_reason_or_a_condition_is_refused(self):
        good = {"reason": "chance", "note": "n", "motifs": ["hexose"]}
        raw = json.loads((self.root / "rules.json").read_text(encoding="utf-8"))
        path = self.root / "withheld.json"

        def load(entries):
            raw["grade"] = {**GRADE, "withheld": entries}
            path.write_text(json.dumps(raw), encoding="utf-8")
            return load_rules(path)

        self.assertEqual(load([good]).grade["withheld"], [good])
        for bad in ({**good, "reason": ""}, {**good, "note": ""}, {"reason": "chance", "note": "n"},
                    {**good, "motifs": ["hexos"]}, {**good, "elements": ["X"]}, {**good, "modes": "pos"},
                    {**good, "formula_sources": ["msfinder"]}, {**good, "element": ["F"]},
                    {**good, "reason": "above_line"}):
            with self.assertRaises(RuleFileError, msg=str(bad)):
                load([bad])
        with self.assertRaises(RuleFileError):
            load([good, good])

    def test_the_elements_are_those_of_the_first_formula_and_of_the_one_used(self):
        first, second = parse_formula("C6H12O6"), parse_formula("C5H9ClO2S")
        self.assertEqual(formula_elements([first, second], 1), "C H O")
        self.assertEqual(formula_elements([first, second], 2), "C H O S Cl")
        self.assertEqual(formula_elements([second, first], 2), "C H O S Cl")
        self.assertEqual(formula_elements([None, first], None), "")
        self.assertEqual(formula_elements(None, None), "")

    def test_a_grade_needs_its_settings(self):
        raw = json.loads((self.root / "rules.json").read_text(encoding="utf-8"))
        raw["grade"] = {"min_right": 0.9, "min_known": 20}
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
            rate("hexose.pos.t", "small", "library", 0.05, 100),
            rate("hexose.pos.t", "small", "predicted", 0.26, 1124, "no")])
        self.ce_path = self.out.parent / "ce.tsv"
        self.ce_path.write_text("unit_key\talignment_id\tce\tce_unit\tce_note\n" + "".join(
            f"u1\t{spot}\t30\tNCE\t\n" for spot in (1, 2, 3)) + "u1\t5\t\t\tnot recorded\n", encoding="utf-8")

    def tearDown(self):
        self.temporary.cleanup()

    def rows(self, name):
        with (self.out / "units" / "u1" / name).open(encoding="utf-8") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_every_tag_is_written_with_its_numbers(self):
        self.assertEqual(annotate(self.rules_path, [self.unit], self.runs, [], self.out)[0]["status"], "ok")
        summary = finalize(self.rules_path, self.rates_path, self.out, self.ce_path)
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
        self.assertEqual((tags["2", "hexose.pos.t"]["ce"], tags["2", "hexose.pos.t"]["ce_unit"]), ("30", "NCE"))
        self.assertEqual((tags["5", "pe.t"]["ce"], tags["5", "pe.t"]["ce_note"]), ("", "not recorded"))
        self.assertEqual(tags["4", "nl.C6H10O5.pos"]["ce_note"], "not in the CE table")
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
        finalize(self.rules_path, self.rates_path, self.out, self.ce_path)
        rate_file(self.rates_path, load_rules(self.rules_path),
                  [rate("hexose.pos.t", "small", "predicted", 0.02, 100)])
        finalize(self.rules_path, self.rates_path, self.out, self.ce_path)
        self.assertEqual(next(row["grade"] for row in self.rows("tags.tsv")
                              if (row["alignment_id"], row["tag_id"]) == ("1", "hexose.pos.t")), "L3-SI")

    def test_a_withheld_name_leaves_the_tag_and_its_numbers(self):
        def run(out, entries):
            raw = json.loads(self.rules_path.read_text(encoding="utf-8"))
            raw["grade"] = {**GRADE, "withheld": entries}
            self.rules_path.write_text(json.dumps(raw), encoding="utf-8")
            rate_file(self.rates_path, load_rules(self.rules_path), [
                rate("hexose.pos.t", "small", source, 0.05, 100) for source in ("library", "predicted")])
            annotate(self.rules_path, [self.unit], self.runs, [], out)
            finalize(self.rules_path, self.rates_path, out, self.ce_path)
            with (out / "units" / "u1" / "tags.tsv").open(encoding="utf-8") as handle:
                return {(row["alignment_id"], row["tag_id"]): row for row in csv.DictReader(handle, delimiter="\t")}

        before = run(self.out, [])
        after = run(self.out.parent / "second", [{"reason": "oxygen", "note": "a test", "elements": ["O"],
                                                  "formula_sources": ["predicted"]}])
        self.assertEqual(before["1", "hexose.pos.t"]["spectrum_formula_source"], "msemblator")
        self.assertEqual(before["2", "hexose.pos.t"]["spectrum_formula_source"], "library")
        self.assertEqual(before["1", "hexose.pos.t"]["formula_elements"], "C H O")
        self.assertEqual({key for key in before if before[key]["grade"] == "L3-SI"},
                         {("1", "hexose.pos.t"), ("2", "hexose.pos.t")})
        changed = after["1", "hexose.pos.t"]
        self.assertEqual((changed["grade"], changed["grade_reason"]), ("notice", "oxygen"))
        self.assertTrue(changed["text"].endswith("; name withheld: a test)"))
        for key in before:
            kept = {name: value for name, value in after[key].items()
                    if key != ("1", "hexose.pos.t") or name not in ("grade", "grade_reason", "text")}
            self.assertEqual(kept, {name: before[key][name] for name in kept})

    def test_a_restart_repeats_only_units_whose_formulas_changed(self):
        annotate(self.rules_path, [self.unit], self.runs, [], self.out)
        formulas = gather_formulas([self.unit], self.runs, [], self.out)

        def todo(found):
            return len(split_done(self.rules_path, [self.unit], self.out, ANNOTATOR_VERSION, found)[0])

        self.assertTrue(formulas)
        self.assertEqual(todo(formulas), 0)
        self.assertEqual(todo({}), 1)
        self.assertEqual(todo({**formulas, ("another", 1): next(iter(formulas.values()))}), 0)
        key = next(iter(formulas))
        self.assertEqual(todo({**formulas, key: ("msfinder", formulas[key][1])}), 1)

    def test_without_a_table_of_energies_no_tag_gets_the_name(self):
        annotate(self.rules_path, [self.unit], self.runs, [], self.out)
        self.assertEqual(finalize(self.rules_path, self.rates_path, self.out)["totals"]["tags_l3si"], 0)
        self.assertEqual({row["grade_reason"] for row in self.rows("tags.tsv") if row["alignment_id"] == "2"
                          and row["tag_id"] == "hexose.pos.t"}, {"no_ce"})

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

        self.assertEqual(holds("OC[C@H]1O[C@@H](Oc2ccccc2)[C@H](O)[C@@H](O)[C@@H]1O"),
                         {"hexose", "glycosyl_any", "polyol"})
        self.assertEqual(holds("COP(=O)(O)O"), {"phosphate", "p_oxyacid"})
        self.assertEqual(holds("CP(=O)(O)O"), {"p_oxyacid"})
        self.assertEqual(holds("CS(=O)(=O)O"), {"sulfo", "sulfur_oxide", "any_sulfur"})
        self.assertEqual(holds("CS(=O)(=O)C"), {"sulfur_oxide", "any_sulfur"})
        self.assertEqual(holds("CS(=O)C"), {"any_sulfur"})
        self.assertEqual(holds("Nc1nc2[nH]cnc2c(=O)[nH]1"), {"purine"})
        self.assertEqual(holds("C[N+](C)(C)CC(O)CC(=O)[O-]"), {"trimethylammonium", "carnitine_backbone"})
        self.assertIsNone(truth("not a structure"))


@unittest.skipUnless(HAS_TOOLS, "needs RDKit, NumPy and pandas")
class RateTest(unittest.TestCase):
    def setUp(self):
        sys.path.insert(0, str(TOOLS))
        import measure_rates
        self.tool = measure_rates

    def test_predicted_rows_keep_the_check_per_instrument_class(self):
        import numpy as np
        n = 200
        row = {"ce_result": "yes", "ce_condition": "any", "ce_min": 0.0, "ce_max": "", "ce_splits": 1.0,
               "range_right_by_class": "Orbitrap/FT=0.9900/900;QTOF-type=0.7000/60;other=0.5000/40"}
        row |= {f"both_{key}": value for key, value in row.items()}
        tested_on = np.array(["Orbitrap/FT"] * 160 + ["QTOF-type"] * 40, dtype=object)
        truth = np.ones(n, dtype=bool)
        truth[160:168] = False          # 8 wrong ones of weight 1 among 32 right ones of weight 2: 64 / 72
        weight = np.where(np.arange(n) < 168, 1.0, 2.0)
        for by_compound, first in ((False, ""), (True, "both_")):
            found = self.tool.predicted_condition(row, np.ones(n, dtype=int), truth, np.arange(n) // 4,
                                                  np.arange(n) // 4 % 2, np.full(n, 30.0), weight, tested_on,
                                                  GRADE, by_compound)
            self.assertEqual(found[first + "range_right_by_class"],
                             "Orbitrap/FT=1.0000/160;QTOF-type=0.8889/40;other=0.5000/40")
        few = self.tool.right_by_class(row["range_right_by_class"], truth, np.arange(n) >= 180, tested_on, weight, 30)
        self.assertEqual(few, "Orbitrap/FT=0.9900/900;QTOF-type=0.7000/60;other=0.5000/40")

    def test_references_outside_the_mass_limit_are_left_out(self):
        import numpy as np
        import pandas as pd
        from reference_mass import read_limits, reference_mz, run_shift, testable
        for kind, mz in (("[M+H]+", 181.070665), ("[M-2H]2-", 89.024418), ("[2M+Na]+", 383.116005),
                         ("[M+H-H2O]+", 163.060100), ("[M+CH3COO]-", 239.077241)):
            self.assertAlmostEqual(reference_mz("C6H12O6", kind), mz, places=4)
        self.assertTrue(np.isnan(reference_mz("C6H12O6", "[M+Xy]+")) and np.isnan(reference_mz("", "[M+H]+")))
        # a run that measures 8 ppm too high, with a fourth of its references 20 to 40 ppm away
        error = np.concatenate([8 + np.linspace(-2, 2, 75), np.linspace(-40, -20, 25)])
        self.assertAlmostEqual(run_shift(error, 2.5), 8.0, delta=0.1)
        self.assertEqual(run_shift(error[:10], 2.5), 0.0)
        mz = reference_mz("C6H12O6", "[M+H]+")
        table = pd.DataFrame({"unit_key": "a", "instrument_class": "Orbitrap/FT", "formula": "C6H12O6",
                              "reference_adduct": "[M+H]+", "precursor_mz": mz * (1 + error * 1e-6)})
        table.loc[0, "formula"] = "not a formula"
        limits = read_limits(["Orbitrap/FT=5", "QTOF-type=8"])
        self.assertEqual(testable(table, limits).tolist(), [False] + [True] * 74 + [False] * 25)
        with self.assertRaises(ValueError):
            testable(table, read_limits(["QTOF-type=8"]))
        with self.assertRaises(ValueError):
            read_limits(["5"])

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

    def test_a_condition_is_chosen_on_one_half_and_tested_on_the_other(self):
        import numpy as np
        from ce_condition import condition, halves
        names = np.repeat([f"compound {i}" for i in range(200)], 2)
        code, half = np.repeat(np.arange(200), 2), halves(names)
        self.assertTrue(0.35 < half.mean() < 0.65 and (half[0::2] == half[1::2]).all())
        ce = np.tile([20.0, 50.0], 200)
        right = (ce > 45) | (code % 2 == 0)         # half of the tags are wrong at 20, none at 50
        row = condition(right, ce, code, names, GRADE, self.tool.share)
        self.assertEqual((row["ce_condition"], row["ce_min"], row["ce_max"], row["ce_result"]),
                         (">= 25", 25, "", "yes"))
        self.assertEqual((row["test_wrong"], row["test_n"], row["ce_splits"]), (0, (half == 1).sum() / 2, 1))
        only_a = right & (half == 0) | (ce > 45) & (half == 0)
        self.assertEqual(condition(only_a, ce, code, names, GRADE, self.tool.share)["ce_result"], "no")
        few = condition(right[:40], ce[:40], code[:40], names[:40], GRADE, self.tool.share)
        self.assertEqual(few["ce_result"], "few")
        unknown = condition(right, np.full(400, np.nan), code, names, GRADE, self.tool.share)
        self.assertEqual((unknown["with_ce_n"], unknown["ce_result"]), (0, "few"))

    def test_common_compounds_do_not_carry_the_line_per_compound(self):
        import numpy as np
        from ce_condition import CONDITIONS, condition
        code = np.concatenate([np.repeat(np.arange(40), 20), np.arange(40, 100)])   # 40 common compounds, 60 rare ones
        right = (code < 40) | (code % 3 == 0)
        names, ce = np.char.add("compound ", code.astype(str)), np.full(len(code), 30.0)
        each = dict.fromkeys((name for name, _, _ in CONDITIONS),
                             self.tool.per_compound(np.ones(len(code), bool), code))
        self.assertAlmostEqual(each["any"][code == 0].sum(), 1)
        self.assertEqual(condition(right, ce, code, names, GRADE, self.tool.share)["ce_result"], "yes")
        self.assertEqual(condition(right, ce, code, names, GRADE, self.tool.share, each)["ce_result"], "no")

    def test_energies_that_are_not_the_one_of_the_spectrum_stay_empty(self):
        from spectrum_ce import readable, used_energy
        deep = "F:\\" + "a" * 238
        self.assertEqual([readable(text) for text in (deep, deep[:240], "/" + "a" * 300)],
                         ["\\\\?\\" + deep, deep[:240], "/" + "a" * 300])
        orbitrap, tof = ("Orbitrap/FT", "Q Exactive"), ("QTOF-type", "TripleTOF 6600")
        self.assertEqual(used_energy("30", "30", "DDA", *orbitrap), (30.0, "NCE", ""))
        self.assertEqual(used_energy("27.5", "27.5", "DDA", *orbitrap)[1], "NCE mean of steps")
        self.assertEqual(used_energy("-42", "-42", "DDA", *tof), (42.0, "eV", ""))
        self.assertEqual(used_energy("0", "0", "DDA", *tof), (None, "", "not recorded"))
        self.assertIsNone(used_energy("15", "15", "DDA", "QTOF-type", "SHIMADZU LCMS-9030")[0])
        self.assertIsNone(used_energy("10", "10;30", "DIA", *orbitrap)[0])
        self.assertEqual(used_energy("10", "10;30", "DDA", *orbitrap)[0], 10.0)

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
