"""Inputs of an L3-SI V1 run: unit spectra, unit metadata and formula candidates.

- Spectra: every representative MS/MS of the unit's newest alignment (`AlignResult-*.mdmsp`), joined to its
  representative candidate (`.mdcandidate.tsv`) for the evidence tier, as the msemblator export does.
- Unit metadata: acquisition (DDA/DIA) and instrument class, from the dev-set entry and the unit's run manifest.
- Formula candidates, in priority order:
  1. for LBM2 and VS21-strict spectra, the library hit's formula as the only candidate, used only when the hit's
     reference adduct equals the spectrum's precursor type;
  2. msemblator's raw MS-FINDER list (`work/formula/msfinder_output/Formula result-*.txt`), in file order, joined
     by `name_map.tsv`; the same MS-FINDER build and parameter file as the K2 calibration.
  3. the list of MS-FINDER run alone (`msfinder_batch`), in file order.
  A spectrum with none has no formula candidates, and formula lists skip it with a reason.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

from ..msemblator_export import latest_alignment_stem, representative_tiers
from ..msemblator_driver import EXIT_FAILED_STEPS, EXIT_OK
from ..parsers import read_msp, sha256_file
from .formula import Vector, parse_formula
from .rules import instrument_class

LIBRARY_GATE_TIERS = ("LBM2", "VS21 strict")
_CHUNK = re.compile(r"c\d{3,}$")


@dataclass
class UnitSpectrum:
    alignment_id: int
    mode: str                 # pos|neg|"" (unknown)
    precursor_mz: float
    precursor_type: str
    peaks: list
    tier: str
    library_formula: Vector | None
    library_adduct_ok: bool


def ion_mode_token(text: str) -> str:
    value = (text or "").strip().lower()
    if value.startswith("pos") or value == "+":
        return "pos"
    if value.startswith("neg") or value == "-":
        return "neg"
    return ""


def input_stat(output: Path) -> dict:
    """Name, size and modification time of the files a unit is read from, to see later whether they changed."""
    stem = latest_alignment_stem(output)
    stat = {}
    for name in (f"{stem}.mdmsp", f"{stem}.mdcandidate.tsv"):
        info = (output / name).stat()
        stat[name] = [info.st_size, info.st_mtime_ns]
    return stat


def read_unit(output: Path) -> tuple[list[UnitSpectrum], dict]:
    """Representative spectra of a unit and the counts explaining what was read."""
    stem = latest_alignment_stem(output)
    tiers = representative_tiers(output, stem)
    counts = {"records": 0, "no_peak_id": 0, "isotope": 0, "no_peaks": 0}
    spectra = []
    for record in read_msp(output / f"{stem}.mdmsp"):
        counts["records"] += 1
        peak_id = record.comment_tokens.get("PEAKID")
        if peak_id is None:
            counts["no_peak_id"] += 1
            continue
        if record.comment_tokens.get("ISOTOPE", "M+0") != "M+0":
            counts["isotope"] += 1
            continue
        peaks = [(mz, i) for mz, i in record.peaks if i > 0 and mz == mz and i == i and mz > 0]
        if not peaks or not record.fields.get("PRECURSORMZ"):
            counts["no_peaks"] += 1
            continue
        spot = int(peak_id)
        tier, candidate = tiers.get(spot, ("unassigned", {}))
        precursor_type = record.fields.get("PRECURSORTYPE", "").strip()
        library_formula, adduct_ok = None, False
        if tier in LIBRARY_GATE_TIERS:
            library_formula = parse_formula(candidate.get("formula", ""))
            adduct = (candidate.get("reference_adduct") or "").strip()
            adduct_ok = bool(adduct) and adduct == precursor_type
        spectra.append(UnitSpectrum(spot, ion_mode_token(record.fields.get("IONMODE", "")),
                                    float(record.fields["PRECURSORMZ"]), precursor_type, peaks, tier,
                                    library_formula, adduct_ok))
    sources = {name: sha256_file(output / name) for name in (f"{stem}.mdmsp", f"{stem}.mdcandidate.tsv")}
    return spectra, {"alignment_stem": stem, "counts": counts, "sources": sources}


# MS-DIAL's acquisition types of an analysis input; SWATH and AIF are both data-independent
_ACQUISITION = {"DDA": "DDA", "DIA": "DIA", "SWATH": "DIA", "AIF": "DIA"}


def _acquisition(*values) -> str:
    """The first value that names a known acquisition type, as DDA or DIA; "unknown" when none does."""
    for value in values:
        known = _ACQUISITION.get(str(value or "").strip().upper())
        if known:
            return known
    return "unknown"


def _header_models(manifest: dict) -> list[str]:
    """Mass-spectrometer models the raw metadata preflight read from the file headers. Some readers give no model or
    only a generic text ("Agilent instrument model"), which names no tolerance class."""
    summary = (manifest.get("raw_metadata_preflight") or {}).get("summary") or {}
    return sorted({(item.get("instrument_model") or "").strip() for item in summary.get("per_file") or []} - {""})


def unit_metadata(unit: dict) -> dict:
    """Acquisition, instrument and tolerance class of a unit.

    Acquisition is the dev-set field, else the mode MS-DIAL ran the unit with (the manifest's project), else the
    declared one. The instrument class comes from the raw file headers when they name a model: a repository's
    declared instrument can be the LC system, or another instrument of the same study. Otherwise it comes from the
    declared text. Headers that name two classes give "other", the class without an instrument assumption.
    """
    manifest, project = {}, {}
    path = Path(unit["output_dir"]).parent / "provenance" / "run-manifest.json"
    if path.exists():
        manifest = json.loads(path.read_text(encoding="utf-8"))
        project = manifest.get("project") or {}
    settings = ((project.get("repository_metadata") or {}).get("catalog_handoff") or {}) \
        .get("technical_settings") or {}
    if unit.get("dia") is not None:
        acquisition = "DIA" if unit["dia"] else "DDA"
    else:
        acquisition = _acquisition(project.get("acquisition_mode"), settings.get("acquisition_mode"))
    declared = unit.get("instrument") or settings.get("instrument") or ""
    models = _header_models(manifest)
    classes = {instrument_class(model) for model in models} - {"other"}
    if classes:
        tolerance_class, source = (classes.pop(), "raw_header") if len(classes) == 1 else ("other", "headers_differ")
    else:
        tolerance_class, source = instrument_class(declared), "declared"
    return {"acquisition": acquisition, "instrument": declared, "header_models": models,
            "instrument_class": tolerance_class, "instrument_class_source": source}


def _planned_inputs(run: Path) -> dict | None:
    """chunk output folder (relative to the run) -> the chunk's entry in the batch plan; None without a plan."""
    plan = run / "plan.json"
    if not plan.exists():
        return None
    data = json.loads(plan.read_text(encoding="utf-8"))
    return {chunk["output_dir"].replace("\\", "/"): chunk for chunk in data.get("chunks", [])}


def _chunk_wanted(entry: dict | None, folder_unit: str, wanted_units: set[str] | None) -> bool:
    """A chunk of a listed export names its units in the plan; any other chunk belongs to the unit of its folder."""
    if wanted_units is None:
        return True
    return bool(wanted_units & set((entry or {}).get("unit_keys") or [folder_unit]))


def _read_formula_result(path: Path, id_map: dict, lists: dict, max_candidates: int) -> None:
    """Append the formulas of one `Formula result` table to {key: [vector or None, in file order]}."""
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = id_map.get((row.get("File name") or "").strip())
            if key is None:
                continue
            bucket = lists.setdefault(key, [])
            if len(bucket) < max_candidates:
                bucket.append(parse_formula(row.get("Formula", "")))


def _msfinder_formula_failed(failed_steps) -> bool:
    """The driver records failed steps as "<step>:<tool>", the tool as MS-Emblator logs it (MS-FINDER or MSFinder)."""
    for entry in failed_steps or []:
        step, _, tool = str(entry).partition(":")
        if step.strip().lower() == "formula" and tool.strip().lower().replace("-", "").replace(" ", "") == "msfinder":
            return True
    return False


def _chunk_ok(chunk: Path, planned: dict | None, run: Path) -> tuple[bool, str]:
    if planned is None:
        return False, "no_plan"
    record = chunk / "msemblator_run.json"
    if not record.exists() or not (chunk / "name_map.tsv").exists():
        return False, "missing_record_or_name_map"
    data = json.loads(record.read_text(encoding="utf-8"))
    if not data.get("name_map_ok", False):
        return False, "name_map_not_ok"
    relative = chunk.relative_to(run).as_posix()
    if relative not in planned:
        return False, "chunk_not_in_plan"
    expected = planned[relative].get("chunk_sha256")
    if not expected or data.get("input_sha256") != expected:
        return False, "input_sha256_differs_from_plan"
    if data.get("exit_code") not in (EXIT_OK, EXIT_FAILED_STEPS):
        return False, "run_did_not_complete"
    if _msfinder_formula_failed(data.get("failed_steps")):
        return False, "msfinder_formula_failed"
    return True, "ok"


def read_msemblator_formulas(runs: list[Path], wanted_units: set[str] | None = None,
                             max_candidates: int = 100) -> tuple[dict, dict]:
    """{(unit_id, alignment_id): [neutral formula vectors or None, in MS-FINDER file order]} and a provenance record.

    Every chunk folder `units/<unit>/<selection>/cNNN` of every run is read; `cNNN.failed-N` folders are skipped, and
    so is every chunk of a run without a batch plan, a chunk whose input differs from the plan, a run that did not
    complete (driver exit code other than 0 or 1) and a run whose MS-FINDER formula step failed. A spectrum that
    appears in two chunks keeps its first list and is counted as a duplicate.
    """
    formulas: dict = {}
    provenance = {"runs": [], "chunks_used": 0, "chunks_skipped": {}, "duplicates": 0}
    for run in runs:
        planned = _planned_inputs(run)
        run_record = {"run": run.name, "chunks": 0, "plan": planned is not None}
        for chunk in sorted(path for path in run.glob("units/*/*/c*") if _CHUNK.match(path.name)):
            unit_key = chunk.parent.parent.name
            if not _chunk_wanted((planned or {}).get(chunk.relative_to(run).as_posix()), unit_key, wanted_units):
                continue
            ok, reason = _chunk_ok(chunk, planned, run)
            if not ok:
                provenance["chunks_skipped"][reason] = provenance["chunks_skipped"].get(reason, 0) + 1
                continue
            id_map = {}
            with (chunk / "name_map.tsv").open(encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    id_map[row["msemblator_id"]] = (row["unit_id"], int(row["alignment_id"]))
            lists: dict = {}
            digest = hashlib.sha256()
            for result in sorted((chunk / "work" / "formula" / "msfinder_output").glob("Formula result-*.txt")):
                digest.update(result.read_bytes())
                _read_formula_result(result, id_map, lists, max_candidates)
            for key, values in lists.items():
                if wanted_units is not None and key[0] not in wanted_units:
                    continue
                if key in formulas:
                    provenance["duplicates"] += 1
                    continue
                formulas[key] = values
            run_record["chunks"] += 1
            provenance["chunks_used"] += 1
            run_record.setdefault("formula_results_sha256", []).append(digest.hexdigest())
        provenance["runs"].append(run_record)
    return formulas, provenance


def read_msfinder_formulas(runs: list[Path], wanted_units: set[str] | None = None,
                           max_candidates: int = 100) -> tuple[dict, dict]:
    """As read_msemblator_formulas, for runs of MS-FINDER alone (`msfinder_batch`).

    A chunk is used only when its record says it is complete, its input is the planned one, its setup is the run's
    setup and its table still has the recorded checksum; the others are counted by reason.
    """
    formulas: dict = {}
    provenance = {"runs": [], "chunks_used": 0, "chunks_skipped": {}, "duplicates": 0}

    def problem(run, chunk, record, setup):
        if record is None:
            return "not_run"
        if not record.get("ok"):
            return "failed"
        if record.get("input_sha256") != chunk["chunk_sha256"]:
            return "input_sha256_differs_from_plan"
        if record.get("setup") != setup:
            return "another_setup"
        table = run / chunk["output_dir"] / record["formula_result"]
        if not table.exists() or sha256_file(table) != record["formula_result_sha256"]:
            return "table_missing_or_changed"
        return None

    for run in runs:
        plan = json.loads((run / "plan.json").read_text(encoding="utf-8"))
        setup = json.loads((run / "setup.json").read_text(encoding="utf-8"))
        run_record = {"run": run.name, "setup": setup, "chunks": 0, "formula_results_sha256": []}
        for chunk in plan["chunks"]:
            if not _chunk_wanted(chunk, chunk["unit_key"], wanted_units):
                continue
            folder = run / chunk["output_dir"]
            path = folder / "msfinder_run.json"
            record = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
            reason = problem(run, chunk, record, setup)
            if reason:
                provenance["chunks_skipped"][reason] = provenance["chunks_skipped"].get(reason, 0) + 1
                continue
            with (run / chunk["manifest"]).open(encoding="utf-8", newline="") as handle:
                id_map = {row["name"]: (row["unit_id"], int(row["alignment_id"]))
                          for row in csv.DictReader(handle, delimiter="\t")}
            lists: dict = {}
            _read_formula_result(folder / record["formula_result"], id_map, lists, max_candidates)
            for key, values in lists.items():
                if wanted_units is not None and key[0] not in wanted_units:
                    continue
                if key in formulas:
                    provenance["duplicates"] += 1
                    continue
                formulas[key] = values
            run_record["chunks"] += 1
            run_record["formula_results_sha256"].append(record["formula_result_sha256"])
            provenance["chunks_used"] += 1
        provenance["runs"].append(run_record)
    return formulas, provenance
