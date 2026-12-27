"""L3-SI V2: write every tag of every spectrum, and beside it how often that tag was right on known spectra.

V1 held a tag back when its list was not precise enough. V2 holds nothing back: each tag of the rule file is present,
absent or not testable (`evaluate`), and a present tag carries its measured error rates and a grade.

Per unit, `units/<unit_key>/` holds
- `states.tsv.gz`: one row per spectrum, one column per tag of either ion mode, with the codes of STATE_CODES;
- `tags.tsv`: one row per present tag: ions or losses, observed m/z, error, relative intensity, formula source, decoy
  numbers, CE, error rates, CE condition, grade and a short text;
- `present.tsv` and `unit.json`: what pass 2 reads. Pass 2 can be repeated with a new table of error rates.
The run holds `tag_dictionary.tsv` (what each tag means), `tag_rates.tsv` (a copy of the table that was used),
`strata.tsv` (decoy numbers) and `summary.json`.

How often a fragment is telling depends on the collision energy (CE). So the numbers beside a tag are those of the known
spectra with a similar CE (CE_BINS), and the name `L3-SI` needs the CE condition of the tag (`ce_condition.py` in
`tools/ws8_l3si`): at that energy more than `min_right` of the tagged known spectra hold the motif, tested on compounds
that did not choose the condition.

Grade of a present tag:
- a strict library match is judged by the small-molecule numbers and an LBM2 lipid by the lipid numbers, both with the
  formula source of the spectrum. An unidentified spectrum may be either: it takes the small-molecule numbers for
  predicted formulas, and is no L3-SI when the lipid numbers are known and do not pass;
- `L3-SI`: the condition of the tag passed its test, the CE of the spectrum is known and meets it, and the tag is not
  below the line on this instrument class. A lipid number does not count alone when the LBM2 rule of a class demands an
  ion of the tag: the small-molecule numbers must pass too;
- a group listed in `grade.withheld` of the rule file keeps its tags but not the name, with the reason given there. It is
  for tags whose error rate was measured on spectra unlike them;
- `notice`: every other measured tag; `not_measured`: too few known cases. `grade_reason` says why.
"""

from __future__ import annotations

import csv
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ..parsers import sha256_file
from .evaluate import NOT_TESTABLE, PRESENT, evaluate, matched_items, scan_start
from .formula import ELEMENTS, ion_mz, mass
from .match import decoy_formula, decoy_mass, usable_formula_shifts, usable_mass_shifts
from .rules import RuleSet, TagList, load_rules, ms2_analyser
from .run import _median, _stratum, _write_unit_json, formulas_sha256, gather_formulas
from .sources import input_stat, read_unit, unit_metadata

ANNOTATOR_VERSION = 4   # continues TAGGER_VERSION of V1; 4: formula elements, formulas_sha256
STATE_CODES = {"present": "1", "absent": "0", "adduct": "a", "no_formula": "f", "below_scan_start": "s",
               "nominal_mass": "m", "formula_too_large": "g", "other ion mode": ""}
STATE_MEANINGS = {
    "1": "present", "0": "absent", "a": "not testable: the tag is defined for other precursor types",
    "f": "not testable: a formula is needed and none is known", "m": "not testable: m/z values without decimals",
    "s": "not testable: its ions lie below the lowest fragment m/z of the unit (a proxy for the scan start, which the "
         "raw headers do not hold)",
    "g": "not testable: the formula is too large for the sub-formula search", "": "the tag belongs to the other ion mode"}
SPECTRUM_COLUMNS = ("unit_key", "alignment_id", "mode", "precursor_type", "precursor_mz", "n_fragments", "tier",
                    "formula_source")
ITEM_COLUMNS = ("item", "expected_mz", "observed_mz", "error_mda", "error_ppm", "relative_intensity")
PRESENT_COLUMNS = ("unit_key", "alignment_id", "tag_id", "layer", "motif", "mode", "acquisition", "tier",
                   "formula_source", "formula_rank", "k", "rule_index", *ITEM_COLUMNS, "within_tolerance",
                   "spectrum_formula_source", "formula_elements")
RATE_COLUMNS = ("wrong", "wrong_n", "wrong_compound", "wrong_compound_n", "fpr", "missed", "missed_n",
                "missed_compound", "missed_compound_n")
# spectra with 5 fragment peaks or more; what the scan-start proxy takes out, and the missed rate if it is not used
PROXY_COLUMNS = ("missed_rich", "missed_rich_n", "below_scan_share", "missed_with_below_scan")
# the CE condition: its result (yes, no, few, unstable), and the test on the compounds that did not choose it
TEST_COLUMNS = ("ce_result", "test_wrong", "test_n", "test_compounds", "test_wrong_lo", "test_wrong_hi",
                "test_wrong_compound", "test_wrong_compound_lo", "test_wrong_compound_hi")
CONDITION_COLUMNS = ("ce_condition", *TEST_COLUMNS, "ce_splits", "test_ce_low", "test_ce_high", "range_wrong",
                     "range_wrong_n", "range_wrong_compound", "range_missed", "range_missed_n", "range_right_by_class",
                     "missed_with_ion", "missed_with_ion_n", "both_ce_condition", "both_ce_result")
TAG_COLUMNS = (*PRESENT_COLUMNS, "ms2_analyser", "ce", "ce_unit", "ce_note", "fdr_background", "fdr_decoy_ratio",
               "rate_set", "rate_ce", *RATE_COLUMNS, "ce_condition", *TEST_COLUMNS, "grade", "grade_reason", "text")
CE_BINS = (("<= 20", 0, 20), ("20-30", 20, 30), ("30-40", 30, 40), ("40-50", 40, 50), ("> 50", 50, float("inf")))


# ------------------------------------------------------------------------------------------------ pass 1

def annotate_unit(rules: RuleSet, unit: dict, formulas: dict, out: Path) -> dict:
    key = unit["unit_key"]
    destination = out / "units" / key
    destination.mkdir(parents=True, exist_ok=True)
    for stale in ("unit.json", "states.tsv.gz", "present.tsv", "tags.tsv"):
        (destination / stale).unlink(missing_ok=True)
    meta = unit_metadata(unit)
    tclass = meta["instrument_class"]
    summary = {"unit_key": key, "tagger_version": ANNOTATOR_VERSION, "rules_version": rules.version,
               "rules_sha256": rules.sha256, "formulas_sha256": formulas_sha256(formulas, key),
               "acquisition": meta["acquisition"], "instrument": meta["instrument"],
               "header_models": meta["header_models"], "instrument_class": tclass,
               "ms2_analyser": ms2_analyser(meta["header_models"], meta["instrument"]), "status": "ok",
               "eligible": {}, "fired": {}, "decoys": {}, "decoys_not_fired": {}, "states": {}}
    try:
        stat = input_stat(Path(unit["output_dir"]))
        spectra, info = read_unit(Path(unit["output_dir"]))
    except (OSError, ValueError, KeyError) as error:
        summary.update(status="unit_skipped", reason=f"{type(error).__name__}: {error}")
        _write_unit_json(destination, summary)
        return summary
    start = scan_start(spectra)
    summary.update(info, input_stat=stat, spectra=len(spectra), lowest_fragment_mz=start)
    shifts = {item.list_id: (usable_formula_shifts if item.family == "formula" else usable_mass_shifts)(
        item, rules.decoy_shifts) for item in rules.lists if item.layer == "motif"}
    with (destination / "present.tsv").open("w", encoding="utf-8", newline="") as present_handle, \
            gzip.open(destination / "states.tsv.gz", "wt", encoding="utf-8", newline="") as states_handle:
        present = csv.DictWriter(present_handle, PRESENT_COLUMNS, delimiter="\t", lineterminator="\n")
        present.writeheader()
        states = csv.writer(states_handle, delimiter="\t", lineterminator="\n")
        states.writerow((*SPECTRUM_COLUMNS, *(item.list_id for item in rules.lists)))
        for item in spectra:
            if item.library_formula is not None and item.library_adduct_ok:
                source, neutral = "library", [item.library_formula]
            else:
                source, neutral = formulas.get((key, item.alignment_id), ("none", None))
                if not neutral or all(v is None for v in neutral):
                    source, neutral = "none", None
            shared: dict = {}
            results = evaluate(rules, item, tclass, source, neutral, start, shared)
            row = [key, item.alignment_id, item.mode, item.precursor_type, round(item.precursor_mz, 5),
                   sum(mz < item.precursor_mz - 0.02 for mz, _ in item.peaks), item.tier, source]
            for tag_list in rules.lists:
                result = results.get(tag_list.list_id)
                if result is None:
                    row.append("")
                    continue
                row.append(STATE_CODES[result.reason or result.state])
                counts = summary["states"].setdefault(tag_list.list_id, {})
                counts[result.reason or result.state] = counts.get(result.reason or result.state, 0) + 1
                if result.state == PRESENT:
                    present.writerow(_present_row(rules, tag_list, item, key, meta, result, source, neutral))
                if tag_list.layer == "motif":
                    _count_decoys(summary, tag_list, item, meta["acquisition"], result, shared,
                                  shifts[tag_list.list_id])
            states.writerow(row)
    _write_unit_json(destination, summary)
    return summary


def formula_elements(neutral: list | None, rank: int | None) -> str:
    """The elements of the first formula of a spectrum and of the one a tag used, such as "C H O P"."""
    chosen = [neutral[0], neutral[rank - 1] if rank else None] if neutral else []
    return " ".join(name for i, name in enumerate(ELEMENTS) if any(v is not None and v[i] for v in chosen))


def _present_row(rules, tag_list, item, key, meta, result, source, neutral) -> dict:
    found = matched_items(rules, tag_list, item, meta["instrument_class"], result)
    return {"unit_key": key, "alignment_id": item.alignment_id, "tag_id": tag_list.list_id,
            "layer": tag_list.layer, "motif": tag_list.motifs[0], "mode": item.mode,
            "acquisition": meta["acquisition"], "tier": item.tier, "formula_source": result.source,
            "formula_rank": result.fire.rank or "", "k": result.k or "", "rule_index": result.fire.rule_index,
            **{column: ";".join(str(entry[column]) for entry in found) for column in ITEM_COLUMNS},
            "within_tolerance": int(all(entry["within_tolerance"] for entry in found)),
            "spectrum_formula_source": source, "formula_elements": formula_elements(neutral, result.fire.rank)}


def _count_decoys(summary, tag_list, item, acquisition, result, shared, shifts) -> None:
    """Decoy counts as in V1: a formula list counts where it had a formula, a mass list everywhere."""
    if result.state == NOT_TESTABLE and result.reason not in ("below_scan_start", "formula_too_large"):
        return
    if tag_list.family == "formula" and not result.candidates:
        return
    stratum = _stratum(tag_list.list_id, item.mode, acquisition, result.source)
    summary["eligible"][stratum] = summary["eligible"].get(stratum, 0) + 1
    fired = result.state == PRESENT
    if fired:
        summary["fired"][stratum] = summary["fired"].get(stratum, 0) + 1
    for name in ("decoys", "decoys_not_fired"):
        summary[name].setdefault(stratum, [0] * len(shifts))
    for position, shift in enumerate(shifts):
        if tag_list.family == "formula":
            hit = decoy_formula(tag_list, shared["context"], list(result.candidates), result.k, shift)
        else:
            hit = decoy_mass(tag_list, shared["spectrum"], shift)
        if hit:
            summary["decoys"][stratum][position] += 1
            if not fired:
                summary["decoys_not_fired"][stratum][position] += 1


def _job(args):
    rules_path, unit, formulas, out = args
    return annotate_unit(load_rules(rules_path), unit, formulas, out)


def annotate(rules_path: Path, units: list, msemblator_runs: list, msfinder_runs: list, out: Path,
             workers: int = 1, formulas: dict | None = None) -> list:
    """Pass 1 of the units. `formulas` is the result of `gather_formulas` where the caller has it already."""
    require_v2(load_rules(rules_path))
    if formulas is None:
        formulas = gather_formulas(units, msemblator_runs, msfinder_runs, out)
    by_unit: dict = {}
    for key, value in formulas.items():
        by_unit.setdefault(key[0], {})[key] = value
    jobs = [(rules_path, unit, by_unit.get(unit["unit_key"], {}), out) for unit in units]
    if workers <= 1:
        return [_job(job) for job in jobs]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_job, jobs))


def require_v2(rules: RuleSet) -> None:
    if not rules.grade:
        raise ValueError("this is a V1 rule file (it has no grade); use l3si-tag")


# ------------------------------------------------------------------------------------------------ pass 2

class Rates:
    """The table of `tools/ws8_l3si/measure_rates.py`: rows by (tag, motif, ion mode, set, formula source)."""

    def __init__(self, path: Path, rules: RuleSet):
        self.sha256 = sha256_file(path)
        self.rows = {}
        with path.open(encoding="utf-8", newline="") as handle:
            head = handle.readline().strip()
            if head != f"# rules_sha256={rules.sha256}":
                raise ValueError("the table of error rates was measured with another rule file")
            for row in csv.DictReader(handle, delimiter="\t"):
                if rules.grade.get("by_compound"):      # the name also asks for the line per compound
                    row.update({key[5:]: value for key, value in row.items() if key.startswith("both_")})
                if row["split"] == "all" or row["split"].startswith("ce="):
                    self.rows[row["tag_id"], row["motif"], row["mode"], row["set"], row["formula_source"],
                              row["split"]] = row

    def get(self, tag_id, motif, mode, known, source):
        return self.rows.get((tag_id, motif, mode, known, source, "all"))


def ce_bin(ce: float | None) -> str:
    """The name of the range of CE_BINS that holds the value; empty without a value."""
    return next((name for name, low, high in CE_BINS if ce is not None and low < ce <= high), "")


def read_energies(path: Path | None) -> dict:
    """{unit_key: {alignment_id: (CE or None, unit, note)}} from the table of `tools/ws8_l3si/spectrum_ce.py`."""
    energies: dict = {}
    if path is None:
        return energies
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            energies.setdefault(row["unit_key"], {})[row["alignment_id"]] = (
                float(row["ce"]) if row["ce"] else None, row["ce_unit"], row["ce_note"])
    return energies


def verdict(row: dict | None, grade: dict, ce: float | None, tclass: str) -> str:
    """`above_line`, or the reason why the tag gets no name. `too_few_known_cases` leaves the question open."""
    if row is None or not row.get("wrong") or int(float(row["wrong_n"] or 0)) < grade["min_known"] \
            or row.get("ce_result", "") in ("", "few"):
        return "too_few_known_cases"
    if row["ce_result"] != "yes":
        return "unstable_ce_condition" if row["ce_result"] == "unstable" else "below_line"
    if ce is None:
        return "no_ce"
    if ce < float(row["ce_min"]) or row["ce_max"] and ce > float(row["ce_max"]):
        return "outside_ce_condition"
    for part in filter(None, row.get("range_right_by_class", "").split(";")):
        name, _, numbers = part.partition("=")
        right, _, n = numbers.partition("/")
        if name == tclass and int(n) >= grade["min_known"] and float(right) <= grade["min_right"]:
            return "below_line_on_this_instrument"
    return "above_line"


def withheld(grade: dict, motif: str, mode: str, spectrum_source: str, elements: str) -> dict | None:
    """The first entry of `grade.withheld` that takes the name from this tag, or None."""
    source = spectrum_source if spectrum_source in ("library", "none") else "predicted"
    here = set(elements.split())
    for entry in grade.get("withheld", ()):
        if ("elements" not in entry or here & set(entry["elements"])) and motif in entry.get("motifs", (motif,)) \
                and mode in entry.get("modes", (mode,)) and source in entry.get("formula_sources", (source,)):
            return entry
    return None


def grade_tag(rates: Rates, grade: dict, tag_id: str, motif: str, mode: str, tier: str, source: str,
              ce: float | None, tclass: str, spectrum_source: str = "", elements: str = ""):
    """(set used, its row or None, grade, reason). `source` is that of the tag (none for a mass list),
    `spectrum_source` that of the spectrum; `elements` as from `formula_elements`."""
    predicted = source if source in ("library", "none") else "predicted"
    rows = {known: rates.get(tag_id, motif, mode, known, predicted) for known in ("small", "lipid")}
    found = {known: verdict(row, grade, ce, tclass) for known, row in rows.items()}
    known = "lipid" if tier == "LBM2" else "small"
    reason = found[known]
    if reason == "above_line":
        if known == "lipid" and rows["lipid"].get("circular") and found["small"] != "above_line":
            reason = "ion_demanded_by_lipid_rule"
        elif tier not in ("LBM2", "VS21 strict") and found["lipid"] not in ("above_line", "too_few_known_cases"):
            reason = "below_line_for_lipids"
    if reason == "above_line":
        reason = (withheld(grade, motif, mode, spectrum_source or source, elements) or {}).get("reason", reason)
    name = {"above_line": "L3-SI", "too_few_known_cases": "not_measured"}.get(reason, "notice")
    return known, rows[known], name, reason


def rates_at(rates: Rates, row: dict | None, ce: float | None, grade: dict) -> tuple[dict, str]:
    """The numbers to print beside a tag: of the CE range of the spectrum, or of all CE where that range has too few."""
    if row is None:
        return {}, ""
    near = rates.rows.get((row["tag_id"], row["motif"], row["mode"], row["set"], row["formula_source"],
                           f"ce={ce_bin(ce)}"))
    if near and near.get("wrong") and int(float(near["wrong_n"])) >= grade["min_known"]:
        return near, ce_bin(ce)
    return row, "all"


def condition_text(row: dict | None) -> str:
    """Such as ">= 40", "any", or empty where no condition passed."""
    return row["ce_condition"] if row and row.get("ce_result") == "yes" else ""


def _percent(row: dict, name: str, unit: str = "") -> str:
    return f"{100 * float(row[name]):.0f} % of {int(float(row[name + '_n'])):,}{unit}"


def tag_text(tag_list: TagList, short: str, row: dict | None, scope: str = "all", needed: str = "",
             note: str = "") -> str:
    """Such as "Hexose tag (CE 30-40: wrong 18 % of 512 spectra, 25 % of 180 compounds; missed 83 % of 2,447; right at
    any CE)". The share of the compounds counts every compound the same. `note` says why the name is withheld."""
    name = f"{short} tag" if tag_list.layer == "motif" else f"{tag_list.name}, {short.lower()}"
    parts = []
    if row and row.get("wrong"):
        parts.append(f"wrong {_percent(row, 'wrong', ' spectra')}")
        if row.get("wrong_compound_n"):
            parts[0] += f", {_percent(row, 'wrong_compound', ' compounds')}"
    if row and row.get("missed"):
        parts.append(f"missed {_percent(row, 'missed')}")
    if not parts:
        return f"{name} (no known cases)"
    parts[0] = f"{'all CE' if scope == 'all' else 'CE ' + scope}: {parts[0]}"
    parts.append("no CE condition" if not needed else "right at any CE" if needed == "any" else f"right at CE {needed}")
    if note:
        parts.append(f"name withheld: {note}")
    return f"{name} ({'; '.join(parts)})"


def finalize(rules_path: Path, rates_path: Path, out: Path, ce_path: Path | None = None) -> dict:
    """Pool the decoys, add CE, rates, grade and text to every present tag, and write the dictionary."""
    rules = load_rules(rules_path)
    require_v2(rules)
    rates = Rates(rates_path, rules)
    energies = read_energies(ce_path)
    by_id = {item.list_id: item for item in rules.lists}
    units = []
    for path in sorted((out / "units").glob("*/unit.json")):
        unit = json.loads(path.read_text(encoding="utf-8"))
        if unit.get("rules_sha256") != rules.sha256 or unit.get("tagger_version") != ANNOTATOR_VERSION:
            raise ValueError(f"unit {unit.get('unit_key')} was tagged with other rules or by another version; use a "
                             "new run directory")
        units.append(unit)
    if not units:
        raise FileNotFoundError(f"no tagged units under {out / 'units'}")
    strata = _pool_decoys([unit for unit in units if unit["status"] == "ok"])
    counts: dict = {}
    reasons: dict = {}
    graded: dict = {}
    notes = {entry["reason"]: entry["note"] for entry in rules.grade.get("withheld", ())}
    with_l3si = tagged = tagged_with_ce = 0
    for unit in units:
        if unit["status"] != "ok":
            continue
        folder = out / "units" / unit["unit_key"]
        here = energies.get(unit["unit_key"], {})
        chosen, seen = set(), {}
        with (folder / "present.tsv").open(encoding="utf-8", newline="") as source, \
                (folder / "tags.tsv").open("w", encoding="utf-8", newline="") as target:
            writer = csv.DictWriter(target, TAG_COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in csv.DictReader(source, delimiter="\t"):
                tag_list = by_id[row["tag_id"]]
                ce, unit_of_ce, note = here.get(row["alignment_id"], (None, "", "not in the CE table"))
                seen[row["alignment_id"]] = ce is not None
                case = (row["tag_id"], row["motif"], row["mode"], row["tier"] if row["tier"] in ("LBM2", "VS21 strict")
                        else "", row["formula_source"], ce, unit["instrument_class"], row["spectrum_formula_source"],
                        row["formula_elements"])
                if case not in graded:
                    known, found, grade, reason = grade_tag(rates, rules.grade, *case)
                    near, scope = rates_at(rates, found, ce, rules.grade)
                    short = rules.motifs.get(row["motif"], {}).get("short", row["motif"])
                    graded[case] = {
                        "rate_set": known, "rate_ce": scope, **{c: near.get(c, "") for c in RATE_COLUMNS},
                        "ce_condition": condition_text(found), **{c: (found or {}).get(c, "") for c in TEST_COLUMNS},
                        "grade": grade, "grade_reason": reason,
                        "text": tag_text(tag_list, short, near, scope, condition_text(found), notes.get(reason, ""))}
                stratum = strata.get(_stratum(row["tag_id"], row["mode"], row["acquisition"], row["formula_source"]))
                writer.writerow({**row, **graded[case], "ms2_analyser": unit["ms2_analyser"],
                                 "ce": "" if ce is None else f"{ce:g}", "ce_unit": unit_of_ce, "ce_note": note,
                                 "fdr_background": "" if not stratum else stratum["fdr_background"],
                                 "fdr_decoy_ratio": "" if not stratum else stratum["fdr_decoy_ratio"]})
                grade, reason = graded[case]["grade"], graded[case]["grade_reason"]
                for table, name in ((counts, grade), (reasons, reason)):
                    total = table.setdefault(row["tag_id"], {})
                    total[name] = total.get(name, 0) + 1
                if grade == "L3-SI":
                    chosen.add(row["alignment_id"])
        with_l3si += len(chosen)
        tagged += len(seen)
        tagged_with_ce += sum(seen.values())
    _write_table(out / "strata.tsv", list(strata.values()))
    (out / "tag_rates.tsv").write_bytes(rates_path.read_bytes())
    _write_dictionary(out / "tag_dictionary.tsv", rules, rates, units)
    summary = {"rules_version": rules.version, "rules_sha256": rules.sha256, "rates_sha256": rates.sha256,
               "ce_sha256": sha256_file(ce_path) if ce_path else None,
               "grade": rules.grade, "state_codes": STATE_MEANINGS,
               "totals": {"units": len(units), "units_skipped": sum(unit["status"] != "ok" for unit in units),
                          "spectra": sum(unit.get("spectra", 0) for unit in units),
                          "spectra_with_tags": tagged, "spectra_with_tags_and_ce": tagged_with_ce,
                          "tags_present": sum(sum(total.values()) for total in counts.values()),
                          "tags_l3si": sum(total.get("L3-SI", 0) for total in counts.values()),
                          "spectra_with_l3si": with_l3si},
               "tags": dict(sorted(counts.items())), "reasons": dict(sorted(reasons.items())),
               "left_out": list(rules.left_out)}
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def _pool_decoys(units: list) -> dict:
    pooled: dict = {}
    for unit in units:
        for stratum, n in unit["eligible"].items():
            entry = pooled.setdefault(stratum, {"n": 0, "t": 0, "all": None, "rest": None})
            entry["n"] += n
            entry["t"] += unit["fired"].get(stratum, 0)
            for name, field in (("all", "decoys"), ("rest", "decoys_not_fired")):
                values = unit[field][stratum]
                entry[name] = values if entry[name] is None else [a + b for a, b in zip(entry[name], values)]
    strata = {}
    for stratum, entry in sorted(pooled.items()):
        tag_id, mode, acquisition, source = stratum.split("|")
        n, t = entry["n"], entry["t"]
        ratio = _median([d / t for d in entry["all"]]) if t else None
        background = _median([min(1.0, d / (n - t) * n / t) for d in entry["rest"]]) if t and n > t else None
        strata[stratum] = {"tag_id": tag_id, "mode": mode, "acquisition": acquisition, "formula_source": source,
                           "eligible": n, "present": t, "decoy_shifts": len(entry["all"]),
                           "decoy_present_median": _median(entry["all"]),
                           "fdr_decoy_ratio": "" if ratio is None else round(ratio, 4),
                           "fdr_background": "" if background is None else round(background, 4)}
    return strata


def _write_table(path: Path, rows: list) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]) if rows else ["tag_id"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _write_dictionary(path: Path, rules: RuleSet, rates: Rates, units: list) -> None:
    """One row per tag and ion mode: definition, ions, rule, source, SMARTS, rates and counts of this run."""
    states: dict = {}
    for unit in units:
        for tag_id, found in unit.get("states", {}).items():
            total = states.setdefault(tag_id, {})
            for name, n in found.items():
                total[name] = total.get(name, 0) + n
    rows = []
    for item in rules.lists:
        modes = [item.mode] if item.mode else ["pos", "neg"]
        tolerance = ("instrument class: " + "; ".join(
            f"{name} max({t:g} mDa, {r:g} ppm)" for name, (t, r) in rules.formula_tolerance.items())
            if item.family == "formula" else f"ion {item.windows['ion_da']:g} Da; loss {item.windows['loss_da']:g} Da"
            + (f" + {item.windows['loss_ppm']:.1f} ppm" if item.windows["loss_ppm"] else ""))
        for mode in modes:
            usable = [rule for rule in item.rules if rule.polarity in ("any", mode.upper())]
            if not usable:
                continue
            expected = []
            for rule in usable:
                for kind, value in rule.items:
                    if item.family == "formula":
                        value = mass(value) if kind == "nl" else ion_mz(value, mode)
                    text = f"{'loss' if kind == 'nl' else 'm/z'} {value:.4f}"
                    if text not in expected:
                        expected.append(text)
            row = {"tag_id": item.list_id, "layer": item.layer, "name": item.name, "motif": item.motifs[0],
                   "motifs": ";".join(item.motifs), "mode": mode, "precursor_types": ";".join(item.adducts) or "any",
                   "formula": item.info.get("formula", ""), "possible_formula": item.info.get("possible_formula", ""),
                   "ions_and_losses": "; ".join(expected), "rules": " OR ".join(rule.text for rule in usable),
                   "mass_tolerance": tolerance, "formula_gate": item.gate, "source": item.info.get("source", ""),
                   "smarts": " | ".join(rules.motifs.get(item.motifs[0], {}).get("smarts", ()))}
            for known, source in (("small", "library"), ("small", "predicted"), ("small", "none"),
                                  ("lipid", "library"), ("lipid", "predicted"), ("lipid", "none")):
                found = rates.get(item.list_id, item.motifs[0], mode, known, source)
                if found is None:
                    continue
                label = known if source != "predicted" else f"{known}_predicted"
                row.update({f"{label}_{column}": found.get(column, "")
                            for column in (*RATE_COLUMNS, *CONDITION_COLUMNS, *PROXY_COLUMNS)})
                if known == "lipid":
                    row["lipid_ion_demanded_by_rule_of"] = found.get("circular", "")
            if item.mode:
                row.update({f"run_{name}": n for name, n in states.get(item.list_id, {}).items()})
            rows.append(row)
    columns = list(dict.fromkeys(column for row in rows for column in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", restval="")
        writer.writeheader()
        writer.writerows(rows)
