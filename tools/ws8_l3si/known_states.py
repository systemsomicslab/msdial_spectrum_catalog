"""Evaluate every tag of a V2 rule file on every known spectrum of the given units: one parquet table of states.

usage: python tools/ws8_l3si/known_states.py --rules <rule file> --units <units JSON> --out <parquet> [--workers 8]
           [--msfinder-run <run folder> ...]

Known: the representative annotation is a strict library match or an LBM2 lipid. Without --msfinder-run the formula
lists get the library formula. With it, only spectra that have MS-FINDER formulas are evaluated, on those formulas, as
an unidentified spectrum would be. Columns: `tag|<id>` holds a code (CODES), `could|<id>` whether any formula could
make the list fire, `item|<id>` whether a peak lies at one of the ions or losses of a motif list.
Reads the units only. The table holds names and structures of private libraries: keep it local.
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from msdial_spectrum_catalog.l3si.evaluate import evaluate, matched_items, scan_start  # noqa: E402
from msdial_spectrum_catalog.l3si.match import FormulaContext, Spectrum  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import load_rules, ms2_analyser  # noqa: E402
from msdial_spectrum_catalog.l3si.select import any_item, could_fire  # noqa: E402
from msdial_spectrum_catalog.l3si.sources import (LIBRARY_GATE_TIERS, read_msfinder_formulas, read_unit,  # noqa: E402
                                                  unit_metadata)
from msdial_spectrum_catalog.msemblator_batch import load_units  # noqa: E402
from msdial_spectrum_catalog.msemblator_export import representative_tiers  # noqa: E402

# 2: a peak lies in the 0.01 Da window of a signal, but outside the mass tolerance of the instrument class
CODES = {"present": 1, "absent": 0, "adduct": -1, "no_formula": -2, "below_scan_start": -3, "nominal_mass": -4,
         "formula_too_large": -5, "not_applicable": -9}
COLUMNS = ("unit_key", "accession", "alignment_id", "tier", "mode", "adduct", "precursor_mz", "n_fragments",
           "acquisition", "instrument_class", "ms2_analyser", "scan_start", "compound", "smiles", "ontology", "name",
           "formula", "reference_adduct")


def states_of_unit(job):
    rules_path, unit, predicted = job
    rules = load_rules(rules_path)
    meta = unit_metadata(unit)
    output = Path(unit["output_dir"])
    try:
        spectra, info = read_unit(output)
    except (OSError, ValueError, KeyError) as error:
        return unit["unit_key"], None, f"{type(error).__name__}: {error}"
    tiers = representative_tiers(output, info["alignment_stem"])
    start = scan_start(spectra)
    ids = [item.list_id for item in rules.lists]
    gated = [item for item in rules.lists if item.family == "formula"]
    signals = [(i, item) for i, item in enumerate(rules.lists) if item.layer == "signal" and item.info.get("formula")]
    motif_lists = [item for item in rules.lists if item.layer == "motif"]
    records, states, possible = [], [], []
    for item in spectra:
        if item.tier not in LIBRARY_GATE_TIERS:
            continue
        if predicted is None:
            source = "library"
            neutral = [item.library_formula] if item.library_formula is not None and item.library_adduct_ok else None
        else:
            source, neutral = "msfinder", predicted.get(item.alignment_id)
            if neutral is None:
                continue
        found = evaluate(rules, item, meta["instrument_class"], source, neutral, start)
        row = [CODES[found[i].reason or found[i].state] if i in found else CODES["not_applicable"] for i in ids]
        for i, tag_list in signals:
            if row[i] == 1 and not matched_items(rules, tag_list, item, meta["instrument_class"],
                                                 found[tag_list.list_id])[0]["within_tolerance"]:
                row[i] = 2
        context = FormulaContext(Spectrum(item.peaks, item.precursor_mz, item.mode),
                                 rules.formula_tolerance[meta["instrument_class"]], rules.precursor_exclusion_da)
        possible.append([tag_list.mode == item.mode and item.precursor_type in tag_list.adducts
                         and could_fire(tag_list, context) for tag_list in gated]
                        + [tag_list.mode in (None, item.mode) and any_item(tag_list, context)
                           for tag_list in motif_lists])
        states.append(row)
        known = tiers[item.alignment_id][1]
        text = {key: (known.get(key) or "").strip()
                for key in ("inchikey", "smiles", "ontology", "name", "formula", "reference_adduct")}
        records.append((unit["unit_key"], unit.get("accession") or unit["unit_key"], item.alignment_id, item.tier,
                        item.mode, item.precursor_type, item.precursor_mz,
                        sum(mz < item.precursor_mz - 0.02 for mz, _ in item.peaks), meta["acquisition"],
                        meta["instrument_class"], ms2_analyser(meta["header_models"], meta["instrument"]),
                        start or 0.0, text["inchikey"][:14] or text["name"], text["smiles"], text["ontology"],
                        text["name"], text["formula"], text["reference_adduct"]))
    return unit["unit_key"], (records, states, possible), len(spectra)


def collect(rules_path: Path, units: list, out: Path, workers: int, msfinder_runs: list) -> None:
    import numpy as np
    import pandas as pd
    started = time.time()
    rules = load_rules(rules_path)
    jobs = []
    if msfinder_runs:
        formulas, provenance = read_msfinder_formulas(msfinder_runs, {unit["unit_key"] for unit in units})
        print("chunks used", provenance["chunks_used"], "skipped", provenance["chunks_skipped"], flush=True)
        by_unit: dict = {}
        for (key, alignment_id), values in formulas.items():
            by_unit.setdefault(key, {})[alignment_id] = values
        jobs = [(rules_path, unit, by_unit[unit["unit_key"]]) for unit in units if unit["unit_key"] in by_unit]
    else:
        jobs = [(rules_path, unit, None) for unit in units]
    records, states, possible, failed, total = [], [], [], {}, 0
    gated = [item.list_id for item in rules.lists if item.family == "formula"]
    with ProcessPoolExecutor(workers) as pool:
        for key, result, info in pool.map(states_of_unit, jobs):
            if result is None:
                failed[key] = info
                continue
            total += info
            records += result[0]
            if result[0]:
                states.append(np.array(result[1], dtype=np.int8))
                possible.append(np.array(result[2], dtype=bool))
    table = pd.concat([pd.DataFrame(records, columns=COLUMNS),
                       pd.DataFrame(np.vstack(states), columns=[f"tag|{item.list_id}" for item in rules.lists]),
                       pd.DataFrame(np.vstack(possible), columns=[f"could|{i}" for i in gated] + [
                           f"item|{item.list_id}" for item in rules.lists if item.layer == "motif"])], axis=1)
    table.attrs["rules_sha256"] = rules.sha256
    table.to_parquet(out, index=False)
    print(len(jobs), "units,", total, "spectra,", len(table), "known; failed", failed, round(time.time() - started), "s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rules", required=True, type=Path)
    parser.add_argument("--units", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--msfinder-run", nargs="*", type=Path, default=[])
    args = parser.parse_args()
    collect(args.rules, load_units(args.units, [])[0], args.out, args.workers, args.msfinder_run)
