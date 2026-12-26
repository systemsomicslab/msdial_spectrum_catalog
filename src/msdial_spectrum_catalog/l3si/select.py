"""Choose the unidentified spectra that can carry a formula-gated tag, before any formula is computed.

A formula list fires only where a peak lies at an item's m/z. Whether it does can be bounded without a formula: a
fragment item has one m/z, and a loss item is placed from the measured precursor, which differs from the candidate's
by at most the mass tolerance the formulas are searched with. A spectrum that passes for no list and no decoy cannot
fire under any candidate, so it needs no formula. Leaving it out lowers N in `fdr_background` and makes that estimate
larger, never smaller.
"""

from __future__ import annotations

import csv
import json
from bisect import bisect_left, bisect_right
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .formula import f32, ion_mz, mass
from .match import FormulaContext, Spectrum, nominal_mass, usable_formula_shifts
from .rules import SECOND_ITEM_MIN, RuleSet, TagList, load_rules
from .sources import LIBRARY_GATE_TIERS, read_unit, unit_metadata

FORMULA_PPM = 10.0   # Ms1Tolerance of the formula search


def could_fire(tag_list: TagList, context: FormulaContext, shift: float = 0.0, formula_ppm: float = FORMULA_PPM) -> bool:
    """Whether some formula candidate within formula_ppm could make the list (shift 0) or its decoy fire."""
    spectrum = context.s

    def reaches(kind, formula, threshold):
        if kind == "pi":
            target, extra = ion_mz(formula, spectrum.mode) + shift, 0.0
        else:
            target = spectrum.precursor_mz - (mass(formula) + shift)
            extra = 1.05 * formula_ppm * 1e-6 * spectrum.precursor_mz
        reach = context.maxtol + extra + 1e-6
        for k in range(bisect_left(spectrum.mzs, target - reach), bisect_right(spectrum.mzs, target + reach)):
            if context.usable[k] and spectrum.rel32[k] >= threshold and \
                    abs(spectrum.mzs[k] - target) <= context.tol[k] + extra + 1e-6:
                return True
        return False

    return any(all(reaches(kind, formula, f32(rule.r) if position == 0 else f32(SECOND_ITEM_MIN))
                   for position, (kind, formula) in enumerate(rule.items)) for rule in tag_list.rules)


def any_item(tag_list: TagList, context: FormulaContext, precursor_ppm: float = 5.0) -> bool:
    """Whether a peak lies at one item of the list at least, whatever the formula and the other item of its rule."""
    spectrum = context.s
    polarity = "POS" if spectrum.mode == "pos" else "NEG"
    for rule in tag_list.rules:
        if rule.polarity not in ("any", polarity):
            continue
        for kind, value in rule.items:
            wide = 0.0
            if tag_list.family == "formula":
                target = ion_mz(value, spectrum.mode) if kind == "pi" else spectrum.precursor_mz - mass(value)
                wide = 0.0 if kind == "pi" else precursor_ppm * 1e-6 * spectrum.precursor_mz
            else:
                target = spectrum.precursor_mz - value if kind == "nl" else value
            for k in range(bisect_left(spectrum.mzs, target - 0.05), bisect_right(spectrum.mzs, target + 0.05)):
                if tag_list.family == "formula":
                    near = context.tol[k] + wide
                elif kind == "nl":
                    near = tag_list.windows["loss_da"] + tag_list.windows["loss_ppm"] * 1e-6 * spectrum.precursor_mz
                else:
                    near = tag_list.windows["ion_da"]
                if spectrum.rel32[k] >= f32(SECOND_ITEM_MIN) and abs(spectrum.mzs[k] - target) <= near:
                    return True
    return False


def select_unit(rules: RuleSet, unit: dict, max_mz: float) -> tuple[list, dict]:
    """Alignment IDs of the unit's unidentified spectra that could carry a tag or fire a decoy, and the counts."""
    counts = {"unidentified_with_adduct": 0, "real": 0, "decoy_only": 0, "above_max_mz": 0}
    meta = unit_metadata(unit)
    spectra, _ = read_unit(Path(unit["output_dir"]))
    lists = [(item, usable_formula_shifts(item, rules.decoy_shifts)) for item in rules.lists
             if item.family == "formula"]
    chosen = []
    for item in spectra:
        mine = [(tag_list, shifts) for tag_list, shifts in lists
                if tag_list.mode == item.mode and item.precursor_type in tag_list.adducts]
        if not mine or item.tier in LIBRARY_GATE_TIERS or nominal_mass(item.peaks):
            continue
        counts["unidentified_with_adduct"] += 1
        context = FormulaContext(Spectrum(item.peaks, item.precursor_mz, item.mode),
                                 rules.formula_tolerance[meta["instrument_class"]], rules.precursor_exclusion_da)
        real = any(could_fire(tag_list, context) for tag_list, _ in mine)
        if not real and not any(could_fire(tag_list, context, s) for tag_list, shifts in mine for s in shifts):
            continue
        if item.precursor_mz >= max_mz:
            counts["above_max_mz"] += 1
            continue
        counts["real" if real else "decoy_only"] += 1
        chosen.append(item.alignment_id)
    return chosen, counts


def _job(args):
    rules_path, unit, max_mz = args
    try:
        return unit["unit_key"], *select_unit(load_rules(rules_path), unit, max_mz), None
    except (OSError, ValueError, KeyError) as error:
        return unit["unit_key"], [], {}, f"{type(error).__name__}: {error}"


def select(rules_path: Path, units: list, out: Path, max_mz: float, group: str, workers: int = 1) -> dict:
    """Write the list (`spectrum_list` format) and `<out>.json` with the counts per unit."""
    totals: dict[str, int] = {}
    per_unit, failed = {}, {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers) as pool, out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("unit_key", "alignment_id", "group"))
        for key, chosen, counts, error in pool.map(_job, [(rules_path, unit, max_mz) for unit in units]):
            if error:
                failed[key] = error
                continue
            writer.writerows((key, alignment_id, group) for alignment_id in chosen)
            per_unit[key] = counts
            for name, value in counts.items():
                totals[name] = totals.get(name, 0) + value
    summary = {"rules_sha256": load_rules(rules_path).sha256, "max_mz": max_mz, "formula_ppm": FORMULA_PPM,
               "units": len(per_unit), "units_failed": failed, "listed": totals.get("real", 0)
               + totals.get("decoy_only", 0), "totals": totals, "per_unit": per_unit}
    out.with_name(out.name + ".json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    return summary
