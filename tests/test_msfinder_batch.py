"""Tests for exporting a list of spectra and running MS-FINDER alone on it, with a stand-in for the console."""

from __future__ import annotations

import contextlib
import csv
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from msdial_spectrum_catalog import msemblator_batch, msfinder_batch
from msdial_spectrum_catalog.l3si.sources import read_msfinder_formulas
from msdial_spectrum_catalog.spectrum_list import make_list_plan, read_list

STEM = "AlignResult-2026"
SETTINGS = ("annotator_id\tmsp_file_path\tevidence_tier\tlibrary_kind\n"
            "msp_high_quality\tX:\\private\\lib.msp\tMSP high quality\tacquired\n")
CANDIDATE_HEADER = ["alignment_master_id", "is_representative", "annotator_id", "annotation_tag_vs1",
                    "evidence_source", "name", "formula", "inchikey", "ontology", "reference_adduct"]
PEAKS = "100.01000\t10\n120.02000\t50\n150.03000\t100\n"

# Writes what `predict` writes: one .fgt per input file and one Formula result table; ends with 1, its success code.
CONSOLE = '''
import sys
from pathlib import Path
folder, out = Path(sys.argv[3]), Path(sys.argv[5])
mode = Path(sys.argv[7]).with_name("mode.txt")
mode = mode.read_text() if mode.exists() else ""
files = sorted(folder.glob("*.msp"))
rows = ["File path\\tFile name\\tTitle\\tFormula\\tFormula score"]
for index, path in enumerate(files):
    if mode == "missing" and index == 0:
        continue
    path.with_suffix(".fgt").write_text("x")
    rows += [f"{path}\\t{path.stem}\\t{path.stem}\\t{formula}\\t1" for formula in ("C6H12O6", "C7H16O5")]
(out / "Formula result-1.txt").write_text("\\n".join(rows) + "\\n")
report = Path(sys.argv[7]).with_name("databases.txt")
if report.exists():
    (out / "Databases-1.txt").write_text(report.read_text())
sys.exit(-1 if mode == "fail" else 1)
'''


def _record(spot, mode="Positive", peaks=PEAKS, isotope="M+0"):
    return (f"NAME: secret name\nPRECURSORMZ: 181.07\nPRECURSORTYPE: [M+H]+\nIONMODE: {mode}\nRETENTIONTIME: 5.5\n"
            f"FORMULA: C9H9\nCOMMENT: |PEAKID={spot}|ISOTOPE={isotope}|\nNum Peaks: {peaks.count(chr(10))}\n{peaks}\n")


class ListRunTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.units = []
        for key, mode in (("u1", "Positive"), ("u2", "Negative"), ("u3", "Positive")):
            output = self.root / key / "output"
            output.mkdir(parents=True)
            (output / f"{STEM}.mdmsp").write_text("".join(_record(n, mode) for n in range(5))
                                                  + _record(5, mode, isotope="M+1")
                                                  + _record(6, mode, peaks="100.01000\t10\n"), encoding="utf-8")
            (output / "msp_annotator_settings.tsv").write_text(SETTINGS, encoding="utf-8")
            with (output / f"{STEM}.mdcandidate.tsv").open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(CANDIDATE_HEADER)
                writer.writerow(["0", "true", "msp_high_quality", "430", "ReferenceSpectrum", "private compound",
                                 "C9H9", "KEY", "class", "[M+H]+"])
            self.units.append({"unit_key": key, "output_dir": str(output)})
        self.list = self.root / "list.tsv"
        self.run_dir = self.root / "runs" / "r1"
        self.msfinder = self.root / "msfinder"
        (self.msfinder / "Resources").mkdir(parents=True)
        (self.msfinder / "MsfinderConsoleApp.exe").write_text("console", encoding="utf-8")
        (self.msfinder / "Resources" / "MsfinderStructureDB-VS15.esd").write_text("db", encoding="utf-8")
        (self.msfinder / "Resources" / "MsfinderFormulaDB-VS13.efd").write_text("formulas", encoding="utf-8")
        self.param = self.root / "param.txt"
        self.param.write_text("FormulaFinder=True\nStructureFinder=False\n", encoding="utf-8")
        console = self.root / "console.py"
        console.write_text(CONSOLE, encoding="utf-8")
        self.command = [sys.executable, str(console)]

    def tearDown(self):
        self.temporary.cleanup()

    def _plan(self, picks, chunk_size=3):
        rows = "".join(f"{unit}\t{spot}\t{group}\n" for unit, spot, group in picks)
        self.list.write_text("unit_key\talignment_id\tgroup\n" + rows, encoding="utf-8")
        return make_list_plan(self.units, self.list, self.run_dir, "r1", chunk_size)

    def _run(self, **options):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(out):
            code = msfinder_batch.run(self.run_dir, self.msfinder, self.param, command=self.command, **options)
        return code, out.getvalue()

    PICKS = [("u1", 1, "a"), ("u1", 2, "a"), ("u2", 1, "a"), ("u3", 1, "a"), ("u3", 3, "a"), ("u1", 0, "b")]

    def test_a_group_is_chunked_across_units_and_one_ion_mode_at_a_time(self):
        plan = self._plan(self.PICKS)
        self.assertEqual([(c["chunk_id"], c["records"]) for c in plan["chunks"]],
                         [("a-neg/list/c000", 1), ("a-pos/list/c000", 3), ("a-pos/list/c001", 1), ("b-pos/list/c000", 1)])
        self.assertEqual([c["order"] for c in plan["chunks"]], [0, 1, 2, 3])
        spectra = set()
        for chunk in plan["chunks"]:
            text = (self.run_dir / chunk["chunk"]).read_text(encoding="utf-8")
            self.assertNotIn("FORMULA", text)
            self.assertNotIn("secret", text)
            spectra |= {line for line in text.splitlines() if line.startswith("NAME")}
            self.assertEqual(len({line for line in text.splitlines() if line.startswith("IONMODE")}), 1)
        self.assertEqual(spectra, {f"NAME: {unit}_{spot}" for unit, spot, _ in self.PICKS})

    def test_a_listed_spectrum_needs_one_peak_only(self):
        self.assertEqual(self._plan([("u1", 6, "a")])["totals"]["records_by_selection"], {"list": 1})

    def test_a_library_identity_goes_to_a_local_manifest_only(self):
        plan = self._plan(self.PICKS)
        manifests = {c["unit_key"]: c["manifest"] for c in plan["chunks"]}
        self.assertTrue(manifests["b-pos"].endswith(".local-vs21.tsv"))
        self.assertTrue(manifests["a-pos"].endswith("_manifest.tsv"))
        self.assertIn("private compound", (self.run_dir / manifests["b-pos"]).read_text(encoding="utf-8"))
        self.assertNotIn("private compound", (self.run_dir / "plan.json").read_text(encoding="utf-8"))

    def test_the_same_list_gives_the_same_chunks(self):
        first = [c["chunk_sha256"] for c in self._plan(self.PICKS)["chunks"]]
        self.run_dir = self.root / "runs" / "r2"
        second = self._plan([self.PICKS[i] for i in (3, 0, 4, 2, 1, 5)])
        self.assertEqual(first, [c["chunk_sha256"] for c in second["chunks"]])

    def test_a_list_that_cannot_be_exported_is_refused(self):
        for picks in ([("u1", 99, "a")], [("u1", 5, "a")], [("nope", 1, "a")]):   # absent, isotope, unknown unit
            with self.assertRaises(SystemExit):
                self._plan(picks)
        self.assertFalse((self.run_dir / "plan.json").exists())
        self.list.write_text("unit_key\talignment_id\tgroup\nu1\t1\ta\nu1\t1\tb\n", encoding="utf-8")
        with self.assertRaises(ValueError):
            read_list(self.list)

    def test_the_method_file_chooses_the_databases_and_the_console_must_have_read_them(self):
        self._plan(self.PICKS)
        resources = self.msfinder / "Resources"
        new = resources / "MsfinderStructureDB-VS16.esd"
        new.write_text("db16", encoding="utf-8")
        with self.assertRaises(SystemExit):   # two structure databases and none is named
            self._run()
        text = self.param.read_text(encoding="utf-8")
        self.param.write_text(text + "StructureDbFileName=MsfinderStructureDB-VS99\n", encoding="utf-8")
        with self.assertRaises(SystemExit):
            self._run()
        self.param.write_text(text + "#FormulaDbFileName=other\nStructureDbFileName=MsfinderStructureDB-VS16\n",
                              encoding="utf-8")
        code, log = self._run(limit=1)
        self.assertIn("does not know StructureDbFileName", log)
        checksums = {path.name: msfinder_batch.sha256(path) for path in resources.iterdir()}
        report = "Database\tFile\tSHA-256\nStructure\tx\t{}\nFormula\tx\t{}\n"
        formula = checksums["MsfinderFormulaDB-VS13.efd"]
        for structure in (checksums["MsfinderStructureDB-VS15.esd"], "not read"):
            (self.root / "databases.txt").write_text(report.format(structure, formula), encoding="utf-8")
            self.assertIn("did not read MsfinderStructureDB-VS16.esd", self._run(limit=1)[1])
        (self.root / "databases.txt").write_text(report.format(checksums[new.name], formula), encoding="utf-8")
        self.assertEqual(self._run()[0], 0)
        setup = json.loads((self.run_dir / "setup.json").read_text(encoding="utf-8"))
        self.assertEqual((setup["structure_database"], setup["formula_database"]),
                         (new.name, "MsfinderFormulaDB-VS13.efd"))

    def test_run_read_and_resume(self):
        plan = self._plan(self.PICKS)
        self.assertEqual(self._run(limit=2)[0], msemblator_batch.EXIT_STOPPED)
        formulas, provenance = read_msfinder_formulas([self.run_dir])
        self.assertEqual(provenance["chunks_skipped"], {"not_run": 2})
        code, log = self._run()
        self.assertEqual((code, log.count(" ok ")), (0, 2))
        self.assertEqual(self._run()[1].strip(), "completed")
        formulas, provenance = read_msfinder_formulas([self.run_dir])
        self.assertEqual(set(formulas), {(unit, spot) for unit, spot, _ in self.PICKS})
        self.assertEqual(len(formulas["u1", 1]), 2)
        self.assertEqual(provenance["chunks_used"], len(plan["chunks"]))
        only, provenance = read_msfinder_formulas([self.run_dir], {"u2"})
        self.assertEqual((set(only), provenance["chunks_used"]), ({("u2", 1)}, 1))
        self.assertFalse(list(self.run_dir.rglob("*.fgt")))

    def test_failures_are_recorded_and_tried_again(self):
        self._plan(self.PICKS)
        mode = self.root / "mode.txt"
        mode.write_text("missing", encoding="utf-8")
        self.assertEqual(self._run(limit=1, stop_after=9)[0], msemblator_batch.EXIT_STOPPED)
        self.assertEqual(msfinder_batch.status(self.run_dir)["failed"], {"a-neg/list/c000": "0 formula files for 1 spectra"})
        mode.write_text("fail", encoding="utf-8")
        code, log = self._run(stop_after=2)
        self.assertEqual(code, msemblator_batch.EXIT_STOPPED)
        self.assertIn("2 chunks failed in a row", log)
        self.assertEqual(read_msfinder_formulas([self.run_dir])[1]["chunks_skipped"], {"failed": 2, "not_run": 2})
        mode.unlink()
        self.assertEqual(self._run()[0], 0)

    def test_one_run_has_one_database(self):
        self._plan(self.PICKS)
        self._run(limit=1)
        (self.msfinder / "Resources" / "MsfinderStructureDB-VS15.esd").rename(
            self.msfinder / "Resources" / "MsfinderStructureDB-VS16.esd")
        code, log = self._run()
        self.assertEqual(code, msfinder_batch.EXIT_REFUSED)
        self.assertIn("or a database differs", log)

    def test_a_changed_table_is_not_read(self):
        self._plan(self.PICKS)
        self._run()
        next(self.run_dir.rglob("Formula result-*.txt")).write_text("changed", encoding="utf-8")
        self.assertEqual(read_msfinder_formulas([self.run_dir])[1]["chunks_skipped"], {"table_missing_or_changed": 1})

    def test_the_stop_file_and_low_memory_hold_the_next_chunk(self):
        self._plan(self.PICKS)
        (self.run_dir / "STOP").touch()
        self.assertEqual(self._run(), (msemblator_batch.EXIT_STOPPED, "stopped: STOP file\n"))
        with mock.patch.object(msemblator_batch, "free_memory_gb", return_value=50.0), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertTrue(msemblator_batch.wait_for_memory(40, self.run_dir / "STOP"))
            self.assertFalse(msemblator_batch.wait_for_memory(100, self.run_dir / "STOP"))
        with mock.patch.object(msemblator_batch, "free_memory_gb", side_effect=[50.0, 120.0]), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertTrue(msemblator_batch.wait_for_memory(100, self.root / "none", poll_seconds=0))

    def test_the_msemblator_planner_takes_a_list(self):
        self._plan(self.PICKS)
        units = self.root / "units.json"
        units.write_text(json.dumps(self.units), encoding="utf-8")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(msemblator_batch.main(["plan", "--devset", str(units), "--list", str(self.list), "--root",
                                                    str(self.root / "msemb"), "--run-id", "x", "--chunk-size", "3"]), 0)
        status = msemblator_batch.status(self.root / "msemb" / "x" / "plan.json")
        self.assertEqual((status["chunks"]["pending"], status["spectra"]["planned"]), (4, 6))


if __name__ == "__main__":
    unittest.main()
