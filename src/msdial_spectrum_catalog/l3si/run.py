"""An L3-SI V1 run: tag every unit (pass 1), then estimate FDR per stratum and decide what is attached (pass 2).

Pass 1 writes, per unit, `units/<unit_key>/fires.tsv` (every spectrum where a list or one of its decoys fired) and
`units/<unit_key>/unit.json` (eligible counts per stratum, skip counts, input checksums). Pass 2 pools the campaign:

- a stratum is (list, ion mode, acquisition DDA|DIA|unknown, formula source). The source is `library` for the formula
  of an identified spectrum, `predicted` for formulas of MS-FINDER, and `none` for lists without a formula gate.
  Identified and unidentified spectra are different populations: the estimate for one says nothing about the other;
- N = eligible spectra, T = spectra where the real list fired, D_s = spectra where the decoy with shift s fired;
- fdr_decoy_ratio = median_s D_s / T (reported; inflated where true positives are common, because shifted items
  also land on genuine fragments of true positives);
- fdr_background = median_s (decoy firing rate among spectra where the real list did not fire) * N / T: the expected
  number of chance fires over the stratum divided by the real fires. This is the gate.

A tag is attached (emitted) when the list's measured precision is at least emission.min_precision, its stratum has
T >= emission.min_fired, and fdr_background <= emission.max_fdr. Everything else is written but not emitted, with
the reason.
"""

from __future__ import annotations

import csv
import hashlib
import json
import platform
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .. import __version__
from ..devset import git_commit
from ..parsers import sha256_file
from .formula import PROTON, ion_formula
from .match import (FormulaContext, Spectrum, decoy_formula, decoy_mass, fire_formula, fire_mass, nominal_mass,
                    usable_formula_shifts, usable_mass_shifts)
from .rules import RuleSet, load_rules, ms2_analyser
from .sources import (input_stat, read_msemblator_formulas, read_msfinder_formulas, read_unit, unit_metadata)

TAGGER_VERSION = 2   # 2: strata by formula source; a run directory holds units of one version

FIRE_COLUMNS = ("unit_key", "alignment_id", "list_id", "tag", "mode", "acquisition", "tier", "gate_source",
                "n_candidates", "k", "fired", "rank", "rule_index", "matched", "decoys")
TAG_COLUMNS = ("unit_key", "alignment_id", "tag", "list_id", "mode", "acquisition", "ms2_analyser", "tier",
               "gate_source", "rank", "rule_index", "matched", "measured_precision", "fdr_background",
               "fdr_decoy_ratio", "provisional", "emitted", "reason")


def _stratum(list_id: str, mode: str, acquisition: str, gate_source: str) -> str:
    source = gate_source if gate_source in ("library", "none") else "predicted"
    return f"{list_id}|{mode}|{acquisition}|{source}"


def _write_unit_json(destination: Path, summary: dict) -> None:
    """unit.json is written last and in one step: its presence says that the unit's fires.tsv is complete."""
    partial = destination / "unit.json.part"
    partial.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    partial.replace(destination / "unit.json")


def formulas_sha256(formulas: dict, unit_key: str) -> str:
    """Checksum of the formulas one unit is tagged with: source and ranked formulas per spectrum."""
    mine = sorted((key[1], source, [None if v is None else list(v) for v in values])
                  for key, (source, values) in formulas.items() if key[0] == unit_key)
    return hashlib.sha256(json.dumps(mine).encode("utf-8")).hexdigest()


def split_done(rules_path: Path, units: list, out: Path, version: int = TAGGER_VERSION,
               formulas: dict | None = None) -> tuple[list, list]:
    """(units to tag, units already tagged into this run directory). A unit is done when it was tagged without an
    error, with the same rule file, from the same alignment files (names, sizes and modification times) and, where
    `formulas` is given, with the same formulas."""
    by_unit: dict = {}
    for key, value in (formulas or {}).items():
        by_unit.setdefault(key[0], {})[key] = value
    rules = load_rules(rules_path)
    todo, done = [], []
    for unit in units:
        record = out / "units" / unit["unit_key"] / "unit.json"
        finished = False
        if record.exists():
            summary = json.loads(record.read_text(encoding="utf-8"))
            if summary.get("status") == "ok" and summary.get("rules_sha256") == rules.sha256 \
                    and summary.get("tagger_version") == version and (
                        formulas is None or summary.get("formulas_sha256")
                        == formulas_sha256(by_unit.get(unit["unit_key"], {}), unit["unit_key"])):
                try:
                    finished = summary.get("input_stat") == input_stat(Path(unit["output_dir"]))
                except OSError:
                    finished = False
        (done if finished else todo).append(unit)
    return todo, done


def tag_unit(rules: RuleSet, unit: dict, formulas: dict, out: Path) -> dict:
    """Pass 1 for one unit; formulas is {(unit_key, alignment_id): (source, [neutral formula vectors or None])}.
    Returns the unit summary that is also written to unit.json."""
    key = unit["unit_key"]
    destination = out / "units" / key
    destination.mkdir(parents=True, exist_ok=True)
    meta = unit_metadata(unit)
    tclass = meta["instrument_class"]
    tolerance = rules.formula_tolerance[tclass]
    for stale in ("unit.json", "fires.tsv", "tags.tsv"):
        (destination / stale).unlink(missing_ok=True)
    summary = {"unit_key": key, "tagger_version": TAGGER_VERSION, "rules_version": rules.version, "rules_sha256": rules.sha256,
               "acquisition": meta["acquisition"], "instrument": meta["instrument"],
               "header_models": meta["header_models"], "instrument_class": tclass,
               "instrument_class_source": meta["instrument_class_source"],
               "status": "ok", "eligible": {}, "fired": {}, "skipped": {}}
    try:
        stat = input_stat(Path(unit["output_dir"]))
        spectra, info = read_unit(Path(unit["output_dir"]))
    except (OSError, ValueError, KeyError) as error:
        summary.update(status="unit_skipped", reason=f"{type(error).__name__}: {error}")
        _write_unit_json(destination, summary)
        return summary
    summary.update(info, input_stat=stat)
    shifts = {}
    for tag_list in rules.lists:
        usable = usable_formula_shifts(tag_list, rules.decoy_shifts) if tag_list.family == "formula" \
            else usable_mass_shifts(tag_list, rules.decoy_shifts)
        shifts[tag_list.list_id] = usable
    summary["decoy_shifts"] = {k: list(v) for k, v in shifts.items()}

    def skip(reason):
        summary["skipped"][reason] = summary["skipped"].get(reason, 0) + 1

    rows = []
    for item in spectra:
        if item.mode not in ("pos", "neg"):
            skip("unknown_ion_mode")
            continue
        if nominal_mass(item.peaks):
            skip("nominal_mass")
            continue
        spectrum = Spectrum(item.peaks, item.precursor_mz, item.mode)
        context = None
        for tag_list in rules.lists:
            gate_source, candidates, k = "none", [], None
            if tag_list.family == "formula":
                if item.mode != tag_list.mode or item.precursor_type not in tag_list.adducts:
                    continue
                source, listed = formulas.get((key, item.alignment_id), ("", None))
                if item.library_formula is not None and item.library_adduct_ok:
                    gate_source, neutral = "library", [item.library_formula]
                elif listed and any(v is not None for v in listed):
                    gate_source, neutral = source, listed
                else:
                    skip(f"no_formula:{tag_list.list_id}")
                    continue
                candidates = [ion_formula(v, item.precursor_type) for v in neutral]
                neutral_mass = item.precursor_mz - PROTON if item.precursor_type == "[M+H]+" \
                    else item.precursor_mz + PROTON
                k = rules.k_for(tag_list.gate, neutral_mass)
                if context is None:
                    context = FormulaContext(spectrum, tolerance, rules.precursor_exclusion_da)
                fire = fire_formula(tag_list, context, candidates, k)
                decoys = [decoy_formula(tag_list, context, candidates, k, s) for s in shifts[tag_list.list_id]]
            else:
                if not any(rule.polarity == "any" or (rule.polarity == "POS") == (item.mode == "pos")
                           for rule in tag_list.rules):
                    continue
                fire = fire_mass(tag_list, spectrum)
                decoys = [decoy_mass(tag_list, spectrum, s) for s in shifts[tag_list.list_id]]
            stratum = _stratum(tag_list.list_id, item.mode, meta["acquisition"], gate_source)
            summary["eligible"][stratum] = summary["eligible"].get(stratum, 0) + 1
            if fire.fired:
                summary["fired"][stratum] = summary["fired"].get(stratum, 0) + 1
            if fire.fired or any(decoys):
                rows.append({
                    "unit_key": key, "alignment_id": item.alignment_id, "list_id": tag_list.list_id,
                    "tag": tag_list.tag, "mode": item.mode, "acquisition": meta["acquisition"], "tier": item.tier,
                    "gate_source": gate_source, "n_candidates": len(candidates), "k": "" if k is None else k,
                    "fired": int(fire.fired), "rank": "" if fire.rank is None else fire.rank,
                    "rule_index": "" if fire.rule_index is None else fire.rule_index,
                    "matched": json.dumps(fire.matched), "decoys": "".join("1" if d else "0" for d in decoys)})
    with (destination / "fires.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, FIRE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary["spectra"] = len(spectra)
    _write_unit_json(destination, summary)
    return summary


def _tag_unit_job(args):
    rules_path, unit, formulas, out = args
    return tag_unit(load_rules(rules_path), unit, formulas, out)


def run_pass1(rules_path: Path, units: list, msemblator_runs: list, out: Path, workers: int = 1,
              msfinder_runs: list = ()) -> list:
    if any(item.layer == "signal" for item in load_rules(rules_path).lists):
        raise ValueError("this is a V2 rule file; use l3si-annotate")
    formulas = gather_formulas(units, msemblator_runs, msfinder_runs, out)
    jobs = []
    for unit in units:
        mine = {k: v for k, v in formulas.items() if k[0] == unit["unit_key"]}
        jobs.append((rules_path, unit, mine, out))
    if workers <= 1:
        results = [_tag_unit_job(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(_tag_unit_job, jobs))
    return results


def gather_formulas(units: list, msemblator_runs: list, msfinder_runs: list, out: Path) -> dict:
    """{(unit_key, alignment_id): (source, formulas)} of the given runs; what was read is recorded in out."""
    wanted = {unit["unit_key"] for unit in units}
    out.mkdir(parents=True, exist_ok=True)
    formulas: dict = {}
    for source, runs, read in (("msfinder", msfinder_runs, read_msfinder_formulas),
                               ("msemblator", msemblator_runs, read_msemblator_formulas)):   # msemblator wins
        found, provenance = read(list(runs), wanted)
        formulas.update({key: (source, values) for key, values in found.items()})
        record_path = out / f"{source}_formulas.json"   # one entry per tagging call, as in run.json
        records = json.loads(record_path.read_text(encoding="utf-8")) if record_path.exists() else []
        records.append({**provenance, "units": sorted(wanted), "spectra_with_formulas": len(found)})
        record_path.write_text(json.dumps(records, indent=2), encoding="utf-8")
    return formulas


def _median(values):
    return statistics.median(values) if values else None


def run_pass2(rules_path: Path, out: Path) -> dict:
    rules = load_rules(rules_path)
    by_id = {item.list_id: item for item in rules.lists}
    emission = rules.emission
    eligible, fired_rows = {}, []
    units = []
    unit_files = sorted((out / "units").glob("*/unit.json"))
    if not unit_files:
        raise FileNotFoundError(f"no tagged units under {out / 'units'}")
    for unit_json in unit_files:
        summary = json.loads(unit_json.read_text(encoding="utf-8"))
        if summary.get("rules_sha256") != rules.sha256:
            raise ValueError(f"unit {summary.get('unit_key')} was tagged with another rule file; re-tag it or use a "
                             "new run directory")
        if summary.get("tagger_version") != TAGGER_VERSION:
            raise ValueError(f"unit {summary.get('unit_key')} was tagged by another version of the tagger; re-tag it "
                             "or use a new run directory")
        units.append(summary)
        if summary.get("status") != "ok":
            continue
        for stratum, n in summary.get("eligible", {}).items():
            eligible[stratum] = eligible.get(stratum, 0) + n
        with (unit_json.parent / "fires.tsv").open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                expected = len(summary["decoy_shifts"][row["list_id"]])
                if len(row["decoys"]) != expected:
                    raise ValueError(f"unit {summary['unit_key']}: {row['list_id']} has {len(row['decoys'])} decoy "
                                     f"bits, the rule file {expected}")
                fired_rows.append(row)
    real, decoy_all, decoy_nonfired = {}, {}, {}
    for row in fired_rows:
        stratum = _stratum(row["list_id"], row["mode"], row["acquisition"], row["gate_source"])
        fired = row["fired"] == "1"
        if fired:
            real[stratum] = real.get(stratum, 0) + 1
        for s, bit in enumerate(row["decoys"]):
            if bit == "1":
                decoy_all.setdefault(stratum, {}).setdefault(s, 0)
                decoy_all[stratum][s] += 1
                if not fired:
                    decoy_nonfired.setdefault(stratum, {}).setdefault(s, 0)
                    decoy_nonfired[stratum][s] += 1
    strata = []
    decision = {}
    for stratum in sorted(eligible):
        list_id, mode, acquisition, formula_source = stratum.split("|")
        tag_list = by_id[list_id]
        n, t = eligible[stratum], real.get(stratum, 0)
        n_shifts = len(usable_formula_shifts(tag_list, rules.decoy_shifts) if tag_list.family == "formula"
                       else usable_mass_shifts(tag_list, rules.decoy_shifts))
        ratios, background = [], []
        for s in range(n_shifts):
            d = decoy_all.get(stratum, {}).get(s, 0)
            dn = decoy_nonfired.get(stratum, {}).get(s, 0)
            if t:
                ratios.append(d / t)
            if t and n > t:   # the chance rate needs spectra where the list did not fire
                background.append(min(1.0, dn / (n - t) * n / t))
        fdr_ratio, fdr_bg = _median(ratios), _median(background)
        precision = tag_list.measured.get("precision")
        if precision is None or precision < emission["min_precision"]:
            emitted, reason = False, "measured_precision_below_bar"
        elif t < emission["min_fired"]:
            emitted, reason = False, "too_few_fires_to_estimate_fdr"
        elif n_shifts == 0:
            emitted, reason = False, "no_usable_decoy_shifts"
        elif fdr_bg is None:
            emitted, reason = False, "fdr_not_estimable"
        elif fdr_bg > emission["max_fdr"]:
            emitted, reason = False, "fdr_above_bar"
        else:
            emitted, reason = True, "emitted"
        decision[stratum] = (emitted, reason, fdr_bg, fdr_ratio)
        strata.append({"list_id": list_id, "tag": tag_list.tag, "mode": mode, "acquisition": acquisition,
                       "formula_source": formula_source, "eligible": n, "fired": t, "fire_rate": round(t / n, 6) if n else None,
                       "decoy_shifts": n_shifts,
                       "decoy_fired_median": _median([decoy_all.get(stratum, {}).get(s, 0)
                                                      for s in range(n_shifts)]),
                       "fdr_decoy_ratio": None if fdr_ratio is None else round(fdr_ratio, 4),
                       "fdr_background": None if fdr_bg is None else round(fdr_bg, 4),
                       "measured_precision": precision, "provisional": tag_list.provisional,
                       "emitted": emitted, "reason": reason})
    with (out / "strata.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(strata[0].keys()) if strata else ["list_id"], delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(strata)
    per_unit = {}
    for row in fired_rows:
        if row["fired"] != "1":
            continue
        stratum = _stratum(row["list_id"], row["mode"], row["acquisition"], row["gate_source"])
        emitted, reason, fdr_bg, fdr_ratio = decision[stratum]
        tag_list = by_id[row["list_id"]]
        per_unit.setdefault(row["unit_key"], []).append({
            **{c: row[c] for c in ("unit_key", "alignment_id", "tag", "list_id", "mode", "acquisition", "tier",
                                   "gate_source", "rank", "rule_index", "matched")},
            "measured_precision": tag_list.measured.get("precision"),
            "fdr_background": "" if fdr_bg is None else round(fdr_bg, 4),
            "fdr_decoy_ratio": "" if fdr_ratio is None else round(fdr_ratio, 4),
            "provisional": int(tag_list.provisional), "emitted": int(emitted), "reason": reason})
    by_analyser = {}
    for unit in units:
        rows = per_unit.get(unit["unit_key"], [])
        analyser = ms2_analyser(unit.get("header_models") or [], unit.get("instrument"))
        for row in rows:
            row["ms2_analyser"] = analyser
        counts = by_analyser.setdefault(analyser, {"units": 0, "tags_fired": 0, "tags_emitted": 0})
        counts["units"] += 1
        counts["tags_fired"] += len(rows)
        counts["tags_emitted"] += sum(row["emitted"] for row in rows)
        with (out / "units" / unit["unit_key"] / "tags.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, TAG_COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    totals = {"units": len(units), "units_skipped": sum(u.get("status") != "ok" for u in units),
              "spectra": sum(u.get("spectra", 0) for u in units),
              "tags_fired": sum(1 for r in fired_rows if r["fired"] == "1"),
              "tags_emitted": sum(1 for rows in per_unit.values() for r in rows if r["emitted"]),
              "spectra_with_emitted_tag": len({(r["unit_key"], r["alignment_id"]) for rows in per_unit.values()
                                               for r in rows if r["emitted"]}),
              "strata_emitted": sum(1 for s in strata if s["emitted"])}
    summary = {"rules_version": rules.version, "rules_sha256": rules.sha256, "emission": emission,
               "totals": totals, "ms2_analyser": dict(sorted(by_analyser.items())), "strata": strata}
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def write_run_record(out: Path, rules_path: Path, units: list, msemblator_runs: list, command: list,
                     devset: Path | None = None, msfinder_runs: list = (), tool: str = "l3si-v1") -> dict:
    """Append this invocation to run.json; a run directory pools every unit tagged into it, so each tagging call
    is kept."""
    rules = load_rules(rules_path)
    path = out / "run.json"
    previous = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"invocations": []}
    if previous["invocations"] and previous["invocations"][0]["rules"]["sha256"] != rules.sha256:
        raise ValueError("this run directory was tagged with another rule file; use a new run directory")
    record = {
        "tool": f"msdial-spectrum-catalog.{tool}", "package_version": __version__,
        "git_commit": git_commit(), "python": sys.version.split()[0], "platform": platform.platform(),
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "rules": {"file": rules_path.name, "version": rules.version, "sha256": rules.sha256},
        "devset": None if devset is None else {"file": devset.name, "sha256": sha256_file(devset)},
        "msemblator_runs": [run.name for run in msemblator_runs],
        "msfinder_runs": [run.name for run in msfinder_runs],
        "units": [unit["unit_key"] for unit in units],
        "command": command,
    }
    previous["invocations"].append(record)
    path.write_text(json.dumps(previous, indent=2), encoding="utf-8")
    return record
