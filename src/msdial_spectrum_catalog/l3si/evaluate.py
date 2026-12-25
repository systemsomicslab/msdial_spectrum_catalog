"""Test one spectrum against every tag of a rule file and say, for each tag, present, absent or not testable.

A tag that could not be tested is no evidence of absence, so it has its own state with a reason:

- ``adduct``: the tag is defined for other precursor types;
- ``no_formula``: a formula list without a formula candidate, for a spectrum that some formula could make fire (when no
  peak lies at any of its items, no formula could, and the tag is absent);
- ``formula_too_large``: every candidate the K rule allows is missing or too large for the sub-formula search;
- ``nominal_mass``: the m/z values carry no decimals;
- ``below_scan_start``: every rule of the tag needs a fragment below the lowest m/z the run recorded. This is a proxy:
  the raw headers of the campaign do not hold the scan range, so the caller passes the lowest fragment m/z of the unit
  (`scan_start`).

A tag whose rules all belong to the other ion mode is not applicable and is left out of the result.
"""

from __future__ import annotations

from dataclasses import dataclass

from .formula import PROTON, capped, ion_formula, ion_mz, mass, subtract
from .match import Fire, FormulaContext, Spectrum, fire_formula, fire_mass, nominal_mass
from .rules import RuleSet, TagList
from .select import could_fire

PRESENT, ABSENT, NOT_TESTABLE = "present", "absent", "not_testable"
MIN_UNIT_SPECTRA = 200   # fewer spectra do not show where the scan starts


@dataclass
class TagResult:
    state: str
    reason: str = ""
    fire: Fire | None = None
    source: str = "none"          # where the formula came from: library, msfinder, msemblator; none for mass lists
    candidates: tuple = ()        # ion formulas, in rank order
    k: int | None = None


def scan_start(spectra) -> float | None:
    """Lowest fragment m/z of a unit's spectra; None when the unit is too small to show it."""
    lowest = [min(mz for mz, _ in item.peaks) for item in spectra if item.peaks]
    return min(lowest) if len(lowest) >= MIN_UNIT_SPECTRA else None


def _applies(tag_list: TagList, mode: str) -> bool:
    if tag_list.mode is not None and tag_list.mode != mode:
        return False
    return tag_list.family == "formula" or any(
        rule.polarity == "any" or (rule.polarity == "POS") == (mode == "pos") for rule in tag_list.rules)


def _rule_in_range(tag_list: TagList, rule, item, start: float) -> bool:
    for kind, value in rule.items:
        if tag_list.family == "formula":
            target = ion_mz(value, item.mode) if kind == "pi" else item.precursor_mz - mass(value)
        else:
            target = value if kind == "ion" else item.precursor_mz - value
        if 0 < target < start - 0.02:
            return False
    return True


def _unfired(tag_list: TagList, item, start, source, candidates, k) -> TagResult:
    rules = [rule for rule in tag_list.rules
             if rule.polarity == "any" or (rule.polarity == "POS") == (item.mode == "pos")]
    if start is not None and not any(_rule_in_range(tag_list, rule, item, start) for rule in rules):
        return TagResult(NOT_TESTABLE, "below_scan_start", None, source, candidates, k)
    return TagResult(ABSENT, "", None, source, candidates, k)


def matched_items(rules: RuleSet, tag_list: TagList, item, instrument_class: str, result: TagResult) -> list[dict]:
    """The peaks behind a present tag: item, expected and observed m/z, error, relative intensity, and whether the
    error is within the mass tolerance of the instrument class (a mass window of 0.01 Da can hold two formulas).

    The error of a loss holds the error of the precursor m/z too, so its tolerance is taken at the precursor m/z.
    """
    fire = result.fire
    precursor = result.candidates[fire.rank - 1] if fire.rank else None
    found = []
    t_mda, r_ppm = rules.formula_tolerance[instrument_class]
    for (kind, value), (label, mz, rel) in zip(tag_list.rules[fire.rule_index].items, fire.matched):
        if tag_list.family == "formula":
            expected = ion_mz(value if kind == "pi" else subtract(precursor, value), item.mode)
        else:
            expected = value if kind == "ion" else item.precursor_mz - value
        error = mz - expected
        scale = item.precursor_mz if kind == "nl" and tag_list.family == "mass" else mz
        found.append({"item": label, "expected_mz": round(expected, 5), "observed_mz": mz,
                      "error_mda": round(error * 1000, 2), "error_ppm": round(error / expected * 1e6, 1),
                      "relative_intensity": rel,
                      "within_tolerance": abs(error) <= max(t_mda / 1000, r_ppm * 1e-6 * scale) + 1e-9})
    return found


def neutral_mass(item) -> float:
    return item.precursor_mz - PROTON if item.precursor_type == "[M+H]+" else item.precursor_mz + PROTON


def evaluate(rules: RuleSet, item, instrument_class: str, source: str, neutral: list | None,
             start: float | None, shared: dict | None = None) -> dict[str, TagResult]:
    """{list_id: TagResult} for one spectrum (`sources.UnitSpectrum`); neutral is its ranked list of neutral formula
    vectors (or None entries), source says where they came from. `shared` receives the prepared spectrum and formula
    context, so that the caller can test decoys on them."""
    if item.mode not in ("pos", "neg"):
        return {}
    results: dict[str, TagResult] = {}
    nominal = nominal_mass(item.peaks)
    spectrum = Spectrum(item.peaks, item.precursor_mz, item.mode)
    context = None
    shared = {} if shared is None else shared
    shared["spectrum"] = spectrum
    usable = bool(neutral) and any(v is not None for v in neutral)
    for tag_list in rules.lists:
        if not _applies(tag_list, item.mode):
            continue
        if tag_list.adducts and item.precursor_type not in tag_list.adducts:
            results[tag_list.list_id] = TagResult(NOT_TESTABLE, "adduct")
            continue
        if nominal:
            results[tag_list.list_id] = TagResult(NOT_TESTABLE, "nominal_mass")
            continue
        candidates, k = (), None
        if tag_list.family == "formula":
            if context is None:
                context = FormulaContext(spectrum, rules.formula_tolerance[instrument_class],
                                         rules.precursor_exclusion_da)
                shared["context"] = context
            if not usable:   # without a peak at any item, no formula could make the list fire: it is absent
                results[tag_list.list_id] = TagResult(NOT_TESTABLE, "no_formula") if could_fire(tag_list, context) \
                    else _unfired(tag_list, item, start, "none", (), None)
                continue
            candidates = tuple(ion_formula(v, item.precursor_type) for v in neutral)
            k = rules.k_for(tag_list.gate, neutral_mass(item))
            if all(v is None or capped(v) for v in candidates[:k]):
                results[tag_list.list_id] = TagResult(NOT_TESTABLE, "formula_too_large", None, source, candidates, k)
                continue
            fire = fire_formula(tag_list, context, list(candidates), k)
        else:
            fire = fire_mass(tag_list, spectrum)
        used = source if tag_list.family == "formula" else "none"
        if fire.fired:
            results[tag_list.list_id] = TagResult(PRESENT, "", fire, used, candidates, k)
        else:
            results[tag_list.list_id] = _unfired(tag_list, item, start, used, candidates, k)
    return results
