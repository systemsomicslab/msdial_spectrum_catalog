"""Tests for L3-SI V1: formula arithmetic, list firing under the formula gate, mass lists, decoys and a run."""

from __future__ import annotations

import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

from msdial_spectrum_catalog.l3si.formula import (has_subformula, ion_formula, ion_mz, mass, parse_formula,
                                                  valid_fragment)
from msdial_spectrum_catalog.l3si.match import (FormulaContext, Spectrum, decoy_mass, fire_formula, fire_mass,
                                                nominal_mass, usable_formula_shifts, usable_mass_shifts)
from msdial_spectrum_catalog.l3si.rules import RuleFileError, instrument_class, load_rules, ms2_analyser
from msdial_spectrum_catalog.l3si.run import run_pass1, run_pass2, split_done
from msdial_spectrum_catalog.l3si.sources import unit_metadata

ORBITRAP = (1.25, 5.0)
QTOF = (3.25, 14.0)

# quercetin 3-O-hexoside, [M+H]+ C21H21O12+; the aglycone ion after losing C6H10O5 is C15H11O7+
Q3G = parse_formula("C21H20O12")
WRONG = parse_formula("C22H24O11")
AGLYCONE_MZ = ion_mz(parse_formula("C15H11O7"), "pos")
PRECURSOR_MZ = ion_mz(ion_formula(Q3G, "[M+H]+"), "pos")


def rule_file(path: Path, min_fired: int = 20) -> Path:
    data = {
        "rules_version": "l3si-rules-test",
        "formula_tolerance": {"Orbitrap/FT": {"T_mda": 1.25, "R_ppm": 5.0},
                              "QTOF-type": {"T_mda": 3.25, "R_ppm": 14.0},
                              "other": {"T_mda": 3.25, "R_ppm": 11.5}},
        "k_rule": {"bins": [0, 200, 300, 1000], "k": [1, 1, 2, 1]},
        "precursor_exclusion_da": 0.020,
        "decoy_shifts": [-11, -9, -7, -5, -3, 3, 5, 7, 9, 11],
        "emission": {"min_precision": 0.9, "max_fdr": 0.10, "min_fired": min_fired},
        "lists": [
            {"list_id": "hexose.pos.t", "tag": "hexose", "family": "formula", "mode": "pos",
             "adducts": ["[M+H]+"], "gate": "K_A", "rules": [{"items": [["nl", "C6H10O5"]], "r": 0.05}],
             "measured": {"precision": 0.95}},
            {"list_id": "pe.t", "tag": "phosphoethanolamine", "family": "mass", "mode": None, "gate": "none",
             "rules": [{"items": [["nl", 141.0191], ["ion", 142.0264]], "r": 0.2, "polarity": "any"}],
             "windows": {"ion_da": 0.010, "loss_da": 0.010, "loss_ppm": 17.5},
             "measured": {"precision": 0.92}, "provisional": True},
        ],
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


class FormulaTest(unittest.TestCase):
    def test_parse_and_ion_formula(self):
        self.assertEqual(parse_formula("FO3S")[parse_formula("FO3S").index(1)], 1)
        self.assertIsNone(parse_formula("C6H12O6X"))
        self.assertIsNone(parse_formula(""))
        self.assertIsNone(ion_formula(parse_formula("C6H12O6"), "[M+2H]2+"))
        self.assertEqual(ion_formula(parse_formula("C6H12O6"), "[M+NH4]+"), parse_formula("C6H16O6N"))
        self.assertEqual(ion_formula(parse_formula("C6H12O6"), "[M+CHO2]-"), parse_formula("C7H13O8"))
        self.assertIsNone(ion_formula(parse_formula("C"), "[M-H]-"))
        self.assertAlmostEqual(mass(parse_formula("C6H12O6")), 180.06339, places=4)
        self.assertAlmostEqual(PRECURSOR_MZ, 465.10275, places=4)

    def test_valid_fragment_needs_containment_a_heavy_atom_and_rdbe(self):
        precursor = ion_formula(Q3G, "[M+H]+")
        self.assertTrue(valid_fragment(parse_formula("C15H11O7"), precursor))
        self.assertFalse(valid_fragment(parse_formula("C15H11O7P"), precursor))
        self.assertFalse(valid_fragment(parse_formula("H2"), precursor))
        self.assertFalse(valid_fragment(parse_formula("C2H20"), precursor))

    def test_bounded_subformula_search(self):
        precursor = ion_formula(Q3G, "[M+H]+")
        self.assertTrue(has_subformula(precursor, AGLYCONE_MZ, "pos", 0.002))
        self.assertTrue(has_subformula(precursor, AGLYCONE_MZ, "pos", 0.002, require="C"))
        self.assertFalse(has_subformula(precursor, AGLYCONE_MZ, "pos", 0.002, require="S"))
        self.assertFalse(has_subformula(precursor, AGLYCONE_MZ + 0.5, "pos", 0.002))

    def test_instrument_classes(self):
        self.assertEqual(instrument_class("Nexera/ZenoTof 7600"), "QTOF-type")
        self.assertEqual(instrument_class("Shimadzu, LCMS-9030"), "QTOF-type")
        self.assertEqual(instrument_class("LC, Nexera X2; MS, Q Exactive HF (Thermo Fisher Scientific Inc.)"),
                         "Orbitrap/FT")
        self.assertEqual(instrument_class("LC-ESI-ITFT"), "Orbitrap/FT")
        self.assertEqual(instrument_class("Waters Xevo-G2-XS"), "QTOF-type")
        self.assertEqual(instrument_class("Waters Xevo TQ-S"), "other")
        self.assertEqual(instrument_class(""), "other")

    def test_ms2_analyser_is_unknown_for_ion_trap_hybrids_and_unknown_models(self):
        for models, declared, expected in (
                (["Q Exactive HF-X Orbitrap"], "", "Orbitrap/FT"),
                (["Orbitrap Exploris 240"], "", "Orbitrap/FT"),
                (["QuadrupoleTimeOfFlight"], "Agilent 6530 QTOF", "TOF"),
                (["TripleTOF 5600", "TripleTOF 6600"], "", "TOF"),
                (["Agilent instrument model"], "Agilent 6546 QTOF", "TOF"),
                ([], "Shimadzu, LCMS-9030", "TOF"),
                (["LTQ FT"], "", "unknown"),
                (["LTQ Orbitrap XL"], "Q Exactive", "unknown"),   # the header wins
                (["Orbitrap Fusion Lumos"], "", "unknown"),
                (["Orbitrap ID-X"], "", "unknown"),
                (["Thermo Electron instrument model"], "Thermo Orbitrap IQ-X Tribrid", "unknown"),
                (["Q Exactive", "LTQ FT"], "", "unknown"),
                (["Q Exactive", "TripleTOF 6600"], "", "unknown"),
                ([], "Orbitrap", "unknown"),
                ([], "Waters Acquity UPLC", "unknown"),
                ([], None, "unknown")):
            with self.subTest(models=models, declared=declared):
                self.assertEqual(ms2_analyser(models, declared), expected)


class UnitMetadataTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.unit = {"unit_key": "u", "output_dir": str(Path(self.temporary.name) / "output")}

    def tearDown(self):
        self.temporary.cleanup()

    def _meta(self, ran="DDA", declared_mode="DDA", instrument="", models=(), **unit):
        provenance = Path(self.temporary.name) / "provenance"
        provenance.mkdir(exist_ok=True)
        manifest = {"project": {"acquisition_mode": ran, "repository_metadata": {"catalog_handoff": {
                        "technical_settings": {"acquisition_mode": declared_mode, "instrument": instrument}}}},
                    "raw_metadata_preflight": {"summary": {"per_file": [{"instrument_model": m} for m in models]}}}
        (provenance / "run-manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        return unit_metadata({**self.unit, **unit})

    def test_swath_and_aif_runs_are_dia(self):
        self.assertEqual(self._meta("SWATH", "DIA")["acquisition"], "DIA")
        self.assertEqual(self._meta("AIF", "AIF")["acquisition"], "DIA")
        self.assertEqual(self._meta("SWATH", "DDA")["acquisition"], "DIA")   # the mode it ran with decides
        self.assertEqual(self._meta("DDA", "DIA")["acquisition"], "DDA")
        self.assertEqual(self._meta("", "SWATH")["acquisition"], "DIA")
        self.assertEqual(self._meta("", "Unknown")["acquisition"], "unknown")
        self.assertEqual(self._meta("SWATH", dia=False)["acquisition"], "DDA")   # a dev-set field stays first

    def test_the_raw_header_names_the_instrument_when_the_repository_names_the_lc(self):
        meta = self._meta(instrument="Agilent 1100 HPLC (Agilent Technologies)", models=["LTQ FT", "LTQ FT"])
        self.assertEqual((meta["instrument_class"], meta["instrument_class_source"]), ("Orbitrap/FT", "raw_header"))
        self.assertEqual(meta["header_models"], ["LTQ FT"])
        meta = self._meta(instrument="Waters Acquity UPLC", models=["XEVO-QTOFMS"])
        self.assertEqual(meta["instrument_class"], "QTOF-type")

    def test_the_raw_header_wins_over_another_declared_instrument(self):
        meta = self._meta(instrument="Agilent 6545 QTOF", models=["Q Exactive"])
        self.assertEqual(meta["instrument_class"], "Orbitrap/FT")
        self.assertEqual(meta["instrument"], "Agilent 6545 QTOF")
        self.assertEqual(meta["instrument_class_source"], "raw_header")

    def test_headers_without_a_model_leave_the_declared_instrument(self):
        for models in ((), ("",), ("Agilent instrument model",)):
            meta = self._meta(instrument="Agilent 6546 QTOF", models=models)
            self.assertEqual((meta["instrument_class"], meta["instrument_class_source"]), ("QTOF-type", "declared"))

    def test_headers_of_two_classes_give_other(self):
        meta = self._meta(instrument="Q Exactive", models=["Q Exactive", "TripleTOF 6600"])
        self.assertEqual((meta["instrument_class"], meta["instrument_class_source"]), ("other", "headers_differ"))

    def test_a_unit_without_a_manifest_uses_its_own_fields(self):
        meta = unit_metadata({**self.unit, "dia": True, "instrument": "ZenoTOF 7600"})
        self.assertEqual((meta["acquisition"], meta["instrument_class"]), ("DIA", "QTOF-type"))
        self.assertEqual(unit_metadata(self.unit)["acquisition"], "unknown")


class FormulaListTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.rules = load_rules(rule_file(Path(self.temporary.name) / "rules.json"))
        self.hexose = self.rules.lists[0]

    def tearDown(self):
        self.temporary.cleanup()

    def _context(self, peaks, tolerance=ORBITRAP):
        return FormulaContext(Spectrum(peaks, PRECURSOR_MZ, "pos"), tolerance, 0.020)

    def test_fires_under_the_right_candidate_and_respects_k(self):
        peaks = [(AGLYCONE_MZ + 0.0005, 1000.0), (PRECURSOR_MZ, 300.0)]
        right = ion_formula(Q3G, "[M+H]+")
        wrong = ion_formula(WRONG, "[M+H]+")
        fire = fire_formula(self.hexose, self._context(peaks), [right], 1)
        self.assertTrue(fire.fired)
        self.assertEqual(fire.rank, 1)
        self.assertEqual(fire.matched[0][0], "nl:C6H10O5")
        self.assertFalse(fire_formula(self.hexose, self._context(peaks), [wrong, right], 1).fired)
        second = fire_formula(self.hexose, self._context(peaks), [wrong, right], 2)
        self.assertTrue(second.fired)
        self.assertEqual(second.rank, 2)
        self.assertFalse(fire_formula(self.hexose, self._context(peaks), [None, right], 1).fired)

    def test_tolerance_relative_intensity_and_precursor_window(self):
        right = ion_formula(Q3G, "[M+H]+")
        off = [(AGLYCONE_MZ + 0.0030, 1000.0), (PRECURSOR_MZ, 300.0)]
        self.assertFalse(fire_formula(self.hexose, self._context(off), [right], 1).fired)
        self.assertTrue(fire_formula(self.hexose, self._context(off, QTOF), [right], 1).fired)
        weak = [(AGLYCONE_MZ, 40.0), (PRECURSOR_MZ, 1000.0)]   # rel 0.04 < r 0.05
        self.assertFalse(fire_formula(self.hexose, self._context(weak), [right], 1).fired)

    def test_isotope_of_a_stronger_explained_peak_is_not_an_item(self):
        right = ion_formula(Q3G, "[M+H]+")
        peaks = [(AGLYCONE_MZ - 1.003355, 1000.0), (AGLYCONE_MZ, 300.0), (PRECURSOR_MZ, 100.0)]
        context = self._context(peaks)
        context.explained = lambda cand, precursor, peak, require=None: True
        self.assertFalse(fire_formula(self.hexose, context, [right], 1).fired)
        context = self._context(peaks)
        context.explained = lambda cand, precursor, peak, require=None: False
        self.assertTrue(fire_formula(self.hexose, context, [right], 1).fired)

    def test_shifts_landing_on_another_item_are_not_used(self):
        self.assertEqual(len(usable_formula_shifts(self.hexose, self.rules.decoy_shifts)), 10)

    def test_nominal_mass_spectra_are_recognised(self):
        self.assertTrue(nominal_mass([(100.0, 1.0), (163.0004, 2.0)]))
        self.assertFalse(nominal_mass([(100.0, 1.0), (163.0601, 2.0)]))


class CouldFireTest(unittest.TestCase):
    """The bound without a formula never misses a spectrum that fires, or whose decoy fires, under some candidate."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.rules = load_rules(rule_file(Path(self.temporary.name) / "rules.json"))
        self.hexose = self.rules.lists[0]

    def tearDown(self):
        self.temporary.cleanup()

    def test_it_covers_real_and_decoy_fires_within_the_precursor_tolerance(self):
        from msdial_spectrum_catalog.l3si.match import decoy_formula
        from msdial_spectrum_catalog.l3si.select import could_fire
        candidate = ion_formula(Q3G, "[M+H]+")
        random = __import__("random").Random(3)
        fired = decoys = 0
        for _ in range(400):
            shift = random.choice([0.0, 0.0, -3.0, 5.0, 7.0])
            precursor = PRECURSOR_MZ * (1 + random.uniform(-10e-6, 10e-6))
            peak = AGLYCONE_MZ - shift + random.uniform(-0.006, 0.006)
            spectrum = Spectrum([(peak, random.choice([1000.0, 49.0])), (250.01, 1000.0)], precursor, "pos")
            context = FormulaContext(spectrum, random.choice([ORBITRAP, QTOF]), 0.020)
            if fire_formula(self.hexose, context, [candidate], 1).fired:
                fired += 1
                self.assertTrue(could_fire(self.hexose, context))
            if decoy_formula(self.hexose, context, [candidate], 1, shift or 3.0):
                decoys += 1
                self.assertTrue(could_fire(self.hexose, context, shift or 3.0))
        self.assertGreater(fired, 20)
        self.assertGreater(decoys, 5)

    def test_it_drops_a_spectrum_without_a_peak_at_any_item(self):
        from msdial_spectrum_catalog.l3si.select import could_fire
        spectrum = Spectrum([(200.05, 1000.0), (250.01, 900.0)], PRECURSOR_MZ, "pos")
        context = FormulaContext(spectrum, QTOF, 0.020)
        self.assertFalse(could_fire(self.hexose, context))


class MassListTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.rules = load_rules(rule_file(Path(self.temporary.name) / "rules.json"))
        self.pe = self.rules.lists[1]

    def tearDown(self):
        self.temporary.cleanup()

    def test_two_item_rule_and_loss_window(self):
        precursor = 744.5538
        spectrum = Spectrum([(precursor - 141.0191, 1000.0), (142.0264, 50.0)], precursor, "pos")
        fire = fire_mass(self.pe, spectrum)
        self.assertTrue(fire.fired)
        self.assertEqual(fire.rule_index, 0)
        lonely = Spectrum([(precursor - 141.0191, 1000.0)], precursor, "pos")
        self.assertFalse(fire_mass(self.pe, lonely).fired)
        weak = Spectrum([(precursor - 141.0191, 100.0), (142.0264, 1000.0)], precursor, "pos")
        self.assertFalse(fire_mass(self.pe, weak).fired)   # first item 0.1 < r 0.2

    def test_decoy_shifts_move_every_item(self):
        precursor = 744.5538
        spectrum = Spectrum([(precursor - 146.0191, 1000.0), (147.0264, 50.0)], precursor, "pos")
        self.assertFalse(fire_mass(self.pe, spectrum).fired)
        self.assertTrue(decoy_mass(self.pe, spectrum, 5.0))
        self.assertFalse(decoy_mass(self.pe, spectrum, 3.0))
        self.assertEqual(len(usable_mass_shifts(self.pe, self.rules.decoy_shifts)), 10)

    def test_bad_rule_files_are_refused(self):
        path = Path(self.temporary.name) / "bad.json"
        data = json.loads(rule_file(path).read_text(encoding="utf-8"))
        data["decoy_shifts"] = [1, 2]
        path.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(RuleFileError):
            load_rules(path)


STEM = "AlignResult-2026"
SETTINGS = ("annotator_id\tmsp_file_path\tevidence_tier\tlibrary_kind\n"
            "msp_high_quality\tX:\\private\\lib.msp\tMSP high quality\tacquired\n")
CANDIDATE_HEADER = ["alignment_master_id", "is_representative", "annotator_id", "annotation_tag_vs1",
                    "evidence_source", "name", "formula", "reference_adduct"]


def _record(spot, precursor, peaks, ptype="[M+H]+", mode="Positive", isotope="M+0"):
    lines = [f"NAME: Unknown", f"PRECURSORMZ: {precursor:.5f}", f"PRECURSORTYPE: {ptype}", f"IONMODE: {mode}",
             "RETENTIONTIME: 5.5", f"COMMENT: |PEAKID={spot}|ISOTOPE={isotope}|EVIDENCE=Test",
             f"Num Peaks: {len(peaks)}"]
    lines += [f"{mz:.5f}\t{i:.0f}" for mz, i in peaks]
    return "\n".join(lines) + "\n\n"


class RunTest(unittest.TestCase):
    """Spot 1: unresolved, msemblator formula, hexoside; 2: strict library hit, hexoside; 3: library hit with an
    adduct that disagrees; 4: unresolved without a formula; 5: a PE-like spectrum (mass list); 6: an isotope."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        root = Path(self.temporary.name)
        self.output = root / "unit" / "output"
        self.output.mkdir(parents=True)
        (self.output / "msp_annotator_settings.tsv").write_text(SETTINGS, encoding="utf-8")
        with (self.output / f"{STEM}.mdcandidate.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(CANDIDATE_HEADER)
            writer.writerow(["2", "true", "msp_high_quality", "430", "ReferenceSpectrum", "x", "C21H20O12",
                             "[M+H]+"])
            writer.writerow(["3", "true", "msp_high_quality", "430", "ReferenceSpectrum", "x", "C21H20O12",
                             "[M+Na]+"])
        hexoside = [(AGLYCONE_MZ, 1000.0), (PRECURSOR_MZ, 300.0)]
        pe = [(744.5538 - 141.0191, 1000.0), (142.0264, 50.0)]
        records = [_record(1, PRECURSOR_MZ, hexoside), _record(2, PRECURSOR_MZ, hexoside),
                   _record(3, PRECURSOR_MZ, hexoside), _record(4, PRECURSOR_MZ, hexoside),
                   _record(5, 744.5538, pe), _record(6, PRECURSOR_MZ, hexoside, isotope="M+1")]
        (self.output / f"{STEM}.mdmsp").write_text("".join(records), encoding="utf-8")
        chunk = root / "msemb" / "units" / "u1" / "unresolved" / "c000"
        (chunk / "work" / "formula" / "msfinder_output").mkdir(parents=True)
        self.record = chunk / "msemblator_run.json"
        self._write_record()
        self.plan = {"chunks": [{"output_dir": "units/u1/unresolved/c000", "chunk_sha256": "in"}]}
        (root / "msemb" / "plan.json").write_text(json.dumps(self.plan), encoding="utf-8")
        (chunk / "name_map.tsv").write_text("msemblator_id\tname\tunit_id\talignment_id\tstructure_step\n"
                                            "1\tu1_1\tu1\t1\tsent\n", encoding="utf-8")
        (chunk / "work" / "formula" / "msfinder_output" / "Formula result-1.txt").write_text(
            "File path\tFile name\tTitle\tFormula\tFormula score\n"
            "x\t1\t1\tC21H20O12\t3.1\n" "x\t1\t1\tC22H24O11\t2.0\n", encoding="utf-8")
        self.runs = [root / "msemb"]
        self.out = root / "run"
        self.unit = {"unit_key": "u1", "output_dir": str(self.output), "dia": False,
                     "instrument": "Q Exactive HF"}
        self.rules_path = rule_file(root / "rules.json", min_fired=1)

    def tearDown(self):
        self.temporary.cleanup()

    def test_pass1_and_pass2(self):
        results = run_pass1(self.rules_path, [self.unit], self.runs, self.out)
        unit = results[0]
        self.assertEqual(unit["status"], "ok")
        self.assertEqual(unit["counts"]["isotope"], 1)
        self.assertEqual(unit["eligible"]["hexose.pos.t|pos|DDA|predicted"], 1)   # spot 1
        self.assertEqual(unit["eligible"]["hexose.pos.t|pos|DDA|library"], 1)     # spot 2
        self.assertEqual(unit["skipped"]["no_formula:hexose.pos.t"], 3)        # spots 3, 4 and 5
        summary = run_pass2(self.rules_path, self.out)
        with (self.out / "units" / "u1" / "tags.tsv").open(encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        by_spot = {(r["alignment_id"], r["tag"]): r for r in rows}
        self.assertEqual(by_spot[("1", "hexose")]["gate_source"], "msemblator")
        self.assertEqual(by_spot[("2", "hexose")]["gate_source"], "library")
        self.assertEqual(by_spot[("5", "phosphoethanolamine")]["emitted"], "1")
        self.assertEqual(by_spot[("5", "phosphoethanolamine")]["provisional"], "1")
        self.assertNotIn(("3", "hexose"), by_spot)
        self.assertEqual({r["ms2_analyser"] for r in rows}, {"Orbitrap/FT"})
        self.assertEqual(summary["ms2_analyser"], {"Orbitrap/FT": {
            "units": 1, "tags_fired": 3, "tags_emitted": sum(int(r["emitted"]) for r in rows)}})
        self.assertEqual(summary["totals"]["tags_fired"], 3)
        strata = {s["list_id"]: s for s in summary["strata"]}
        self.assertEqual(strata["pe.t"]["fdr_background"], 0.0)
        self.assertTrue(strata["pe.t"]["emitted"])

    def _write_record(self, **changes):
        record = {"name_map_ok": True, "failed_steps": [], "input_sha256": "in", "exit_code": 0, **changes}
        self.record.write_text(json.dumps(record), encoding="utf-8")

    def _formulas(self):
        from msdial_spectrum_catalog.l3si.sources import read_msemblator_formulas
        return read_msemblator_formulas(self.runs)

    def test_a_chunk_is_used_only_when_its_input_matches_the_plan(self):
        formulas, provenance = self._formulas()
        self.assertEqual(len(formulas), 1)
        self.plan["chunks"][0]["chunk_sha256"] = "other"
        (self.runs[0] / "plan.json").write_text(json.dumps(self.plan), encoding="utf-8")
        formulas, provenance = self._formulas()
        self.assertEqual(formulas, {})
        self.assertEqual(provenance["chunks_skipped"], {"input_sha256_differs_from_plan": 1})
        (self.runs[0] / "plan.json").unlink()
        formulas, provenance = self._formulas()
        self.assertEqual(provenance["chunks_skipped"], {"no_plan": 1})

    def test_failed_formula_steps_and_incomplete_runs_drop_the_chunk(self):
        for failed in (["formula:MS-FINDER"], ["formula:MSFinder"], ["formula:ms-finder"]):
            self._write_record(failed_steps=failed, exit_code=1)
            formulas, provenance = self._formulas()
            self.assertEqual(provenance["chunks_skipped"], {"msfinder_formula_failed": 1}, failed)
        self._write_record(failed_steps=["formula:SIRIUS", "structure:MS-FINDER"], exit_code=1)
        self.assertEqual(len(self._formulas()[0]), 1)
        self._write_record(exit_code=2)
        self.assertEqual(self._formulas()[1]["chunks_skipped"], {"run_did_not_complete": 1})

    def test_the_library_formula_needs_an_equal_reference_adduct(self):
        from msdial_spectrum_catalog.l3si.sources import read_unit
        path = self.output / f"{STEM}.mdcandidate.tsv"
        path.write_text(path.read_text(encoding="utf-8").replace("C21H20O12\t[M+H]+", "C21H20O12\t"),
                        encoding="utf-8")
        spectra, _ = read_unit(self.output)
        spot2 = [s for s in spectra if s.alignment_id == 2][0]
        self.assertEqual(spot2.tier, "VS21 strict")
        self.assertFalse(spot2.library_adduct_ok)

    def test_a_unit_that_is_skipped_on_retagging_leaves_no_fires(self):
        run_pass1(self.rules_path, [self.unit], self.runs, self.out)
        (self.output / f"{STEM}.mdmsp").rename(self.output / "moved.txt")
        result = run_pass1(self.rules_path, [self.unit], self.runs, self.out)[0]
        self.assertEqual(result["status"], "unit_skipped")
        self.assertFalse((self.out / "units" / "u1" / "fires.tsv").exists())
        summary = run_pass2(self.rules_path, self.out)
        self.assertEqual(summary["totals"]["tags_fired"], 0)
        self.assertEqual(summary["totals"]["units_skipped"], 1)

    def test_done_units_are_left_out_until_their_files_or_rules_change(self):
        units = [self.unit]
        self.assertEqual(split_done(self.rules_path, units, self.out), (units, []))
        run_pass1(self.rules_path, units, self.runs, self.out)
        self.assertEqual(split_done(self.rules_path, units, self.out), ([], units))
        other = rule_file(Path(self.temporary.name) / "other.json", min_fired=2)
        self.assertEqual(split_done(other, units, self.out), (units, []))
        record = self.out / "units" / "u1" / "unit.json"
        text = record.read_text(encoding="utf-8")
        record.write_text(text.replace('"tagger_version": 2', '"tagger_version": 1'), encoding="utf-8")
        self.assertEqual(split_done(self.rules_path, units, self.out), (units, []))
        with self.assertRaises(ValueError):
            run_pass2(self.rules_path, self.out)
        record.write_text(text, encoding="utf-8")
        msp = self.output / f"{STEM}.mdmsp"
        msp.write_text(msp.read_text(encoding="utf-8") + "\n", encoding="utf-8")
        self.assertEqual(split_done(self.rules_path, units, self.out), (units, []))
        msp.unlink()
        run_pass1(self.rules_path, units, self.runs, self.out)               # unit_skipped is tried again
        self.assertEqual(split_done(self.rules_path, units, self.out), (units, []))

    def test_the_command_takes_a_plain_unit_list_and_skips_done_units(self):
        from msdial_spectrum_catalog.cli import main
        listed = Path(self.temporary.name) / "units.json"
        listed.write_text(json.dumps([{"unit_key": "u1", "workspace": str(self.output.parent)}]), encoding="utf-8")
        command = ["l3si-tag", "--rules", str(self.rules_path), "--out", str(self.out), "--devset", str(listed),
                   "--skip-done"]
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as log:
            self.assertEqual(main(command), 0)
            first = (self.out / "units" / "u1" / "unit.json").stat().st_mtime_ns
            self.assertEqual(main(command), 0)
        self.assertIn("1 units already tagged, 0 to tag", log.getvalue())
        self.assertEqual((self.out / "units" / "u1" / "unit.json").stat().st_mtime_ns, first)
        record = json.loads((self.out / "run.json").read_text(encoding="utf-8"))
        self.assertEqual([call["units"] for call in record["invocations"]], [["u1"], []])

    def test_the_selection_lists_unidentified_spectra_that_could_fire(self):
        from msdial_spectrum_catalog.l3si.select import select
        out = Path(self.temporary.name) / "list.tsv"
        summary = select(self.rules_path, [self.unit], out, 650.0, "l3si")
        rows = out.read_text(encoding="utf-8").splitlines()
        self.assertEqual(rows, ["unit_key\talignment_id\tgroup", "u1\t1\tl3si", "u1\t4\tl3si"])   # 2 and 3: library
        self.assertEqual((summary["listed"], summary["totals"]["real"]), (2, 2))
        self.assertEqual(select(self.rules_path, [self.unit], out, 400.0, "l3si")["totals"]["above_max_mz"], 2)
        broken = {"unit_key": "u9", "output_dir": str(self.output.parent / "none")}
        self.assertEqual(list(select(self.rules_path, [broken], out, 650.0, "l3si")["units_failed"]), ["u9"])

    def test_units_tagged_with_another_rule_file_are_refused(self):
        run_pass1(self.rules_path, [self.unit], self.runs, self.out)
        data = json.loads(self.rules_path.read_text(encoding="utf-8"))
        data["decoy_shifts"] = [-5, 5]
        other = rule_file(Path(self.temporary.name) / "other.json")
        other.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(ValueError):
            run_pass2(other, self.out)

    def test_fdr_is_not_estimable_when_every_eligible_spectrum_fired(self):
        run_pass1(self.rules_path, [self.unit], self.runs, self.out)
        strata = {s["list_id"]: s for s in run_pass2(self.rules_path, self.out)["strata"]}
        # the only eligible hexose spectrum of each formula source fires
        self.assertEqual(strata["hexose.pos.t"]["eligible"], strata["hexose.pos.t"]["fired"])
        self.assertIsNone(strata["hexose.pos.t"]["fdr_background"])
        self.assertEqual(strata["hexose.pos.t"]["reason"], "fdr_not_estimable")


if __name__ == "__main__":
    unittest.main()
