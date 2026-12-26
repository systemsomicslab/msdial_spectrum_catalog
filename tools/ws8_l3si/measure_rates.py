"""Error rates of every tag on the known spectra: one table that the tagger reads (`l3si-annotate --rates`).

usage: python tools/ws8_l3si/measure_rates.py --rules <V2 rules> --states <known_states table> --class-rules <LBM2 rules TSV>
           --phase2 <phase2_results.tsv> --items <phase1b_items.tsv> --vs20 <table with the VS20 compound keys> --out <rates.tsv>
           --ce <collision energies, spectrum_ce.py>
           [--predicted <known_states table with MS-FINDER formulas> --probability <pick_known's probability file>]
           [--max-mass-error Orbitrap/FT=5 QTOF-type=8]

For one tag and one motif, over the known spectra where the tag could be tested:
  wrong  = FP / (TP + FP)   share of the tagged spectra whose compound does not hold the motif
  fpr    = FP / (FP + TN)   share of the spectra without the motif that were tagged
  missed = FN / (TP + FN)   share of the spectra with the motif that were not tagged
each per spectrum and per compound (InChIKey first block), with N and a 95 % interval. Per compound means: draw a
compound, then one of its spectra where the tag could be tested. So a compound that is tagged in 1 of 100 spectra adds
0.01 to FP or TP, not 1. `right_compounds` and `wrong_compounds` count the compounds tagged at least once. A spectrum
where the tag could not be tested is in none of them. The sets are never pooled: `small` strict library matches, `lipid`
LBM2 lipids, `small_not_vs20` the strict matches of compounds that VS20 does not hold, `vs20` the out-of-fold results
of the development library. Rows of kind `union` pool the lists of a motif with the single ions of its block: a sum of
frozen tags, not a rule that was fitted.

Rows with split `all` of the sets `small` and `lipid` also hold the CE condition of the tag (`ce_condition.py`) with its
test on the other half of the compounds, the rates inside the condition (`range_*`) and per instrument class. Rows
with split `ce=...` hold the rates of one range of CE. Columns `both_*` hold the same when the condition is chosen and
tested by spectra and by compounds; `grade.by_compound` in the rule file says which of the two gives the name.

With --max-mass-error a known spectrum counts only if its precursor lies within that many ppm of its reference, after the
shift of the run (`reference_mass.py`). The others are not testable: they are in no row, no CE condition and no split.
The column `reference_ppm` then names the limits.

The interval is Wilson's, with N replaced by the effective N of the variance between compounds. `wrong` per compound is
a ratio of two sums, so its interval comes from DRAWS bootstrap draws of compounds; where all or none are wrong a
bootstrap has no width, and Wilson's interval with the effective number of compounds is used.
The table is made from private libraries: it stays on the machine.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from build_rules_v2 import hill, rows  # noqa: E402
from ce_condition import CONDITIONS, condition, halves  # noqa: E402
from motif_truth import MotifTruth  # noqa: E402
from reference_mass import read_limits, testable  # noqa: E402
from msdial_spectrum_catalog.l3si.formula import ion_mz, mass  # noqa: E402
from msdial_spectrum_catalog.l3si.annotate import CE_BINS, ce_bin  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import load_rules  # noqa: E402

Z = 1.959964
MIN_PEAKS = 5
RATES = ("wrong", "fpr", "missed")
DEMANDED = re.compile(r"^(required|any_of|k_of_n|class_or_chain|chain_gate)")
MIN_SPLIT = 20
COMPOUND = ("wrong_compound", "wrong_compound_lo", "wrong_compound_hi", "wrong_compounds", "right_compounds")
DRAWS = 1000


def wilson(p: float, n: float) -> tuple[float, float]:
    d = 1 + Z * Z / n
    centre = p + Z * Z / (2 * n)
    half = Z * math.sqrt(p * (1 - p) / n + Z * Z / (4 * n * n))
    return max(0.0, (centre - half) / d), min(1.0, (centre + half) / d)


def share(hit: np.ndarray, compound: np.ndarray, weight: np.ndarray | None = None,
          size: np.ndarray | None = None) -> dict:
    """Share of hits per spectrum and per compound. N are the spectra and compounds seen, weighted or not.

    A spectrum counts 1/size for its compound, size being the compound's number of such spectra in the whole set, so
    that every compound has the weight 1. A drawn spectrum stands for `weight` spectra in both counts.
    """
    n = len(hit)
    if n == 0:
        return {}
    weight = np.ones(n) if weight is None else weight
    _, code = np.unique(compound, return_inverse=True)
    m = code.max() + 1
    w = np.bincount(code, weights=weight)
    h = np.bincount(code, weights=weight * hit)
    p = h.sum() / w.sum()
    correction = m / (m - 1) if m > 1 else 1.0
    variance = correction * ((h - p * w) ** 2).sum() / w.sum() ** 2
    n_eff = m if p <= 0 or p >= 1 or variance <= 0 else min(n, p * (1 - p) / variance)
    each = weight / (np.bincount(code)[code] if size is None else size)
    g = np.bincount(code, weights=each)
    q = np.bincount(code, weights=each * hit)
    pc = min(1.0, q.sum() / g.sum())
    vc = correction * ((q - pc * g) ** 2).sum() / g.sum() ** 2
    m_eff = m if pc <= 0 or pc >= 1 or vc <= 0 else pc * (1 - pc) / vc
    low, high = wilson(min(1.0, p), n_eff)
    low_c, high_c = wilson(pc, m_eff)
    return {"": p, "_n": n, "_lo": low, "_hi": high, "_compound": pc, "_compound_n": int(m), "_compound_lo": low_c,
            "_compound_hi": high_c}


def wrong_per_compound(tagged, truth, compound, size, weight=None) -> dict:
    """FP / (TP + FP) when every compound has the same weight. size: spectra of the compound where the tag could be
    tested; a tagged spectrum adds weight/size, so a compound adds the share of its spectra that are tagged."""
    if not tagged.any():
        return {}
    _, code = np.unique(compound[tagged], return_inverse=True)
    each = (np.ones(len(tagged)) if weight is None else weight)[tagged] / size[tagged]
    wrong = ~truth[tagged]
    total = np.bincount(code, weights=each)
    false = np.bincount(code, weights=each * wrong)
    value = false.sum() / total.sum()
    if wrong.all() or not wrong.any():
        low, high = wilson(float(wrong.all()), total.sum() ** 2 / (total ** 2).sum())
        value = float(wrong.all())
    else:   # Poisson counts instead of multinomial ones: untagged compounds add nothing and need not be drawn
        rng = np.random.default_rng(0)
        shares = []
        for _ in range(DRAWS // 100):
            times = rng.poisson(1.0, (100, len(total)))
            below = times @ total
            shares.append((times @ false)[below > 0] / below[below > 0])
        low, high = np.quantile(np.concatenate(shares), (0.025, 0.975))
    return {"wrong_compound": value, "wrong_compound_n": len(total), "wrong_compound_lo": float(low),
            "wrong_compound_hi": float(high), "right_compounds": int((false < total).sum()),
            "wrong_compounds": int((false > 0).sum())}


def per_compound(tested: np.ndarray, compound: np.ndarray) -> np.ndarray:
    """1 / number of tested spectra of the same compound: the weight of a spectrum when every compound counts alike."""
    return 1 / np.maximum(1, np.bincount(compound[tested], minlength=compound.max() + 1))[compound]


def union_state(states: np.ndarray) -> np.ndarray:
    """State of "any member" from states[member, spectrum]. Only spectra that every member takes count (precursor type,
    formula, readable peaks); otherwise a member open to more precursor types would change the spectra counted, and the
    sum could miss more than one of its parts. Of members below the scan start (-3) the others decide."""
    refused = np.where((states < 0) & (states != -3), states, 0).min(axis=0)
    return np.where(refused < 0, refused, np.where((states > 0).any(axis=0), 1, states.max(axis=0)))


def cell(state, truth, compound, fragments, weight=None, size=None) -> dict:
    """One row of numbers. state: code per spectrum (> 0 tagged, 0 not tagged, < 0 not testable). For drawn spectra,
    size is how many testable spectra their compound has in the whole set."""
    tested = state >= 0
    s, t, c = state[tested] > 0, truth[tested], compound[tested]
    w = None if weight is None else weight[tested]
    f = fragments[tested]

    def part(mask):
        return None if w is None else w[mask]

    def count(mask):
        return int(mask.sum()) if w is None else round(float(w[mask].sum()), 1)

    row = {"TP": count(s & t), "FP": count(s & ~t), "FN": count(~s & t), "TN": count(~s & ~t)}
    whole_size = np.bincount(c, minlength=1)[c] if size is None else size[tested]
    for name, hit, base in (("wrong", ~t, s), ("fpr", s, ~t), ("missed", ~s, t)):
        row.update({name + key: value
                    for key, value in share(hit[base].astype(float), c[base], part(base), whole_size[base]).items()})
    row.update(wrong_per_compound(s, t, c, whole_size, w))
    rich = t & (f >= MIN_PEAKS)
    found = share((~s[rich]).astype(float), c[rich], part(rich))
    row.update({"missed_rich": found.get(""), "missed_rich_n": found.get("_n")})
    # the scan start is a proxy: what it takes out of the spectra with the motif, and the missed rate without it
    below = truth & (state == -3)
    whole = below.sum() + t.sum()
    if weight is None and whole:
        row["below_scan_share"] = below.sum() / whole
        row["missed_with_below_scan"] = (below.sum() + (~s & t).sum()) / whole
    return row


def item_masses(tag_list, mode: str) -> list[tuple[str, float]]:
    found = []
    for rule in tag_list.rules:
        if rule.polarity != "any" and (rule.polarity == "POS") != (mode == "pos"):
            continue
        for kind, value in rule.items:
            if tag_list.family == "formula":
                found.append(("nl", mass(value)) if kind == "nl" else ("ion", ion_mz(value, mode)))
            else:
                found.append(("nl" if kind == "nl" else "ion", value))
    return found


class ClassRules:
    """Which ions the LBM2 class rules demand or forbid: a lipid was named with them, so they cannot test a tag."""

    def __init__(self, path: Path):
        self.items = []
        for row in rows(path):
            if row["item_kind"] not in ("ion", "nl") or not row["exact_mass"]:
                continue
            if row["reference"] not in ("-", "precursor") and row["reference"] not in row["adducts"].split("|"):
                continue
            role = "demanded" if DEMANDED.match(row["role"]) else "excluded" if row["role"] == "exclusion" else None
            if role:
                modes = {"Positive": ("pos",), "Negative": ("neg",)}.get(row["ion_mode"], ("pos", "neg"))
                for name in re.sub(r"\s*\(.*?\)", "", row["lbm_class"]).split("/"):
                    self.items += [(name, mode, row["item_kind"], float(row["exact_mass"]), role) for mode in modes]

    def used(self, items: list, mode: str, role: str) -> set[str]:
        return {name for name, m, kind, value, what in self.items if m == mode and what == role
                and any(kind == k and abs(value - v) <= 0.01 for k, v in items)}


def modes_of(tag_list) -> list[str]:
    if tag_list.mode:
        return [tag_list.mode]
    return [mode for mode, name in (("pos", "POS"), ("neg", "NEG"))
            if any(rule.polarity in ("any", name) for rule in tag_list.rules)]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--rules", "--states", "--class-rules", "--phase2", "--items", "--vs20", "--ce", "--out"):
        parser.add_argument(name, required=True, type=Path)
    parser.add_argument("--predicted", type=Path)
    parser.add_argument("--probability", type=Path)
    parser.add_argument("--max-mass-error", nargs="+", default=[], metavar="CLASS=PPM")
    args = parser.parse_args()
    rules = load_rules(args.rules)
    table = pd.read_parquet(args.states)
    limits = read_limits(args.max_mass_error)
    if limits:
        near = testable(table, limits)
        print("reference outside the mass limit, left out:",
              {" ".join(k): int(v) for k, v in table[~near].groupby(["tier", "instrument_class"]).size().items()},
              "of", len(table))
        table = table[near].reset_index(drop=True)
    truth = MotifTruth()
    known = [truth(smiles) for smiles in table.smiles]
    readable = np.array([row is not None for row in known])
    print("no readable structure, left out:", {k: int(v) for k, v in table[~readable].groupby("tier").size().items()})
    table = table[readable].reset_index(drop=True)
    holds = pd.DataFrame(np.array([row for row in known if row is not None]), columns=truth.motifs)
    vs20 = set(pd.read_parquet(args.vs20, columns=["key"])["key"])
    compound = pd.factorize(table["compound"])[0]
    fragments = table["n_fragments"].to_numpy()
    lipid = (table.tier == "LBM2").to_numpy()
    sets = {"small": ~lipid, "lipid": lipid, "small_not_vs20": ~lipid & ~table["compound"].isin(vs20).to_numpy()}
    in_mode = {mode: (table["mode"] == mode).to_numpy() for mode in ("pos", "neg")}
    splits = {f"acquisition={name}": (table.acquisition == name).to_numpy() for name in ("DDA", "DIA")}
    splits |= {f"instrument={name}": (table.instrument_class == name).to_numpy()
               for name in sorted(table.instrument_class.unique())}
    key = ["unit_key", "alignment_id"]
    energy = pd.read_csv(args.ce, sep="\t", usecols=[*key, "ce"]).set_index(key).ce.reindex(
        pd.MultiIndex.from_frame(table[key])).to_numpy()
    table["ce"] = energy
    bins = np.array([ce_bin(None if np.isnan(value) else value) for value in energy])
    ranges = {f"ce={name}": bins == name for name, _, _ in CE_BINS}
    tested_on = table.instrument_class.to_numpy()
    names = table["compound"].astype(str).to_numpy()
    half = halves(names)
    class_rules = ClassRules(args.class_rules)
    ontology = table["ontology"].to_numpy()
    classes = {motif: set(pd.unique(ontology[lipid & holds[motif].to_numpy()])) for motif in truth.motifs}
    out = []

    def of_condition(state, t, part, item_seen, by_compound):
        tagged, tested = part & (state > 0), part & (state >= 0)
        each = {name: per_compound(tested & (energy >= low) & (energy <= high), compound)[tagged]
                for name, low, high in CONDITIONS} if by_compound else None
        row = condition(t[tagged], energy[tagged], compound[tagged], names[tagged], rules.grade, share, each)
        if "ce_condition" in row:
            within = (energy >= row["ce_min"]) & (energy <= (row["ce_max"] or np.inf))
            for name, mask in (("test", tested & within & (half == 1)), ("range", tested & within)):
                found = wrong_per_compound(state[mask] > 0, t[mask], compound[mask],
                                           np.bincount(compound[mask], minlength=1)[compound[mask]])
                row.update({f"{name}_{key}": found.get(key) for key in COMPOUND})
            inside = part & (state >= 0) & (energy >= row["ce_min"]) & (energy <= (row["ce_max"] or np.inf))
            found = cell(state[inside], t[inside], compound[inside], fragments[inside])
            row.update({f"range_{name}": found.get(name) for name in ("wrong", "wrong_n", "missed", "missed_n")})
            hit = inside & (state > 0)
            row["range_right_by_class"] = ";".join(
                f"{name}={t[hit & (tested_on == name)].mean():.4f}/{(hit & (tested_on == name)).sum()}"
                for name in np.unique(tested_on[hit]))
        if item_seen is not None and not by_compound:
            seen = part & (state >= 0) & t & item_seen
            row["missed_with_ion"] = (state[seen] == 0).mean() if seen.any() else None
            row["missed_with_ion_n"] = int(seen.sum())
        return row

    def add(tag_id, kind, motif, mode, source, state, items):
        t = holds[motif].to_numpy()
        demanded = class_rules.used(items, mode, "demanded") & classes[motif]
        excluded = class_rules.used(items, mode, "excluded") - classes[motif]
        head = {"tag_id": tag_id, "kind": kind, "motif": motif, "mode": mode, "formula_source": source}
        for name, mask in sets.items():
            base = mask & in_mode[mode]
            extra = {"circular": "", "excluded_by_rule": ""}
            if name == "lipid":
                extra = {"circular": ";".join(sorted(demanded)), "excluded_by_rule": ";".join(sorted(excluded))}
            parts = [("all", base)]
            if name != "small_not_vs20":
                parts += [(label, base & part) for label, part in (splits | ranges).items()]
            for label, part in parts:
                row = cell(state[part], t[part], compound[part], fragments[part])
                if label != "all" and row.get("wrong_n", 0) < MIN_SPLIT and row.get("missed_n", 0) < MIN_SPLIT:
                    continue
                if label == "all" and kind == "signal":
                    tight = cell(np.where(state[part] == 2, 0, state[part]), t[part], compound[part], fragments[part])
                    row.update(wrong_tight=tight.get("wrong"), wrong_tight_n=tight.get("wrong_n"),
                               wrong_tight_compound=tight.get("wrong_compound"), missed_tight=tight.get("missed"))
                if label == "all" and name != "small_not_vs20" and kind != "union":
                    seen = table[f"item|{tag_id}"].to_numpy() if kind == "motif" else None
                    row.update(of_condition(state, t, part, seen, False))
                    if row["ce_result"] in ("yes", "unstable", "no"):
                        row.update({f"both_{key}": value
                                    for key, value in of_condition(state, t, part, seen, True).items()})
                out.append({**head, "set": name, "split": label, **extra, **row})

    by_motif: dict = {}
    for tag_list in rules.lists:
        state = table[f"tag|{tag_list.list_id}"].to_numpy()
        source = "library" if tag_list.family == "formula" else "none"
        for mode in modes_of(tag_list):
            items = item_masses(tag_list, mode)
            for motif in tag_list.motifs:
                add(tag_list.list_id, tag_list.layer, motif, mode, source, state, items)
                if tag_list.layer == "motif" or motif in tag_list.info.get("block", ()):
                    by_motif.setdefault((motif, mode), []).append((tag_list, state, items))
    for (motif, mode), members in by_motif.items():
        if len(members) < 2:
            continue
        pooled = union_state(np.stack([state for _, state, _ in members]))
        add(f"union.{motif}.{mode}", "union", motif, mode,
            "library" if any(tag_list.family == "formula" for tag_list, _, _ in members) else "none", pooled,
            [item for _, _, items in members for item in items])

    # VS20: spectra per level, formula known, out of fold
    results = {(row["tag"], row["mode"], row["model"], row["level"]): row for row in rows(args.phase2)
               if (row["level"], row["stratum"]) in (("spectrum", "ce:all"), ("compound", "all"))}
    for tag_list in rules.lists:
        if tag_list.layer != "motif" or tag_list.family != "formula":
            continue
        model = "F0" if tag_list.info.get("source", "").startswith("literature") else "RLpub_noCE@0.8"
        head = {"tag_id": tag_list.list_id, "kind": "motif", "motif": tag_list.tag, "mode": tag_list.mode,
                "set": "vs20", "split": "all"}
        row = {}
        for level, suffix in (("spectrum", ""), ("compound", "_compound")):
            found = results.get((tag_list.tag, tag_list.mode, model, level))
            if not found:
                continue
            n, tp, fp, true = (float(found[k]) for k in ("n_units", "tp", "fp", "n_true"))
            if level == "spectrum":
                row.update(TP=int(tp), FP=int(fp), FN=int(true - tp), TN=int(n - true - fp))
            for name, hit, base in (("wrong", fp, tp + fp), ("fpr", fp, n - true), ("missed", true - tp, true)):
                if base:
                    row.update({name + suffix: hit / base, f"{name}{suffix}_n": int(base)})
        out.append({**head, "formula_source": "library", **row})
        measured = tag_list.measured
        if "fired_groups" in measured:   # K2: MS-FINDER formulas, counted in groups of similar compounds
            out.append({**head, "formula_source": "predicted", "wrong_compound": 1 - measured["precision"],
                        "wrong_compound_n": measured["fired_groups"], "wrong_compound_lo": 1 - measured["precision_hi"],
                        "wrong_compound_hi": 1 - measured["precision_lo"], "missed_compound": 1 - measured["recall"],
                        "missed_compound_n": measured["true_groups"]})
    signals = {item.list_id: item for item in rules.lists if item.layer == "signal"}
    for row in rows(args.items):
        kind, _, formula = row["item"].partition(":")
        tag_id = f"{kind}.{hill(formula)}.{row['mode']}" if kind in ("pi", "nl") else ""
        if row["ce_bin"] != "all" or tag_id not in signals or row["tag"] not in signals[tag_id].motifs:
            continue
        tp, fp, true = (int(float(row[k])) for k in ("tp", "fp", "n_true_bin"))
        found = {"TP": tp, "FP": fp, "FN": true - tp, "missed": 1 - tp / true if true else None, "missed_n": true}
        if tp + fp:
            found |= {"wrong": fp / (tp + fp), "wrong_n": tp + fp}
        out.append({"tag_id": tag_id, "kind": "signal", "motif": row["tag"], "mode": row["mode"], "set": "vs20",
                    "split": "all", "formula_source": "library", **found})

    if args.predicted:
        chosen = {(row["tag_id"], row["motif"], row["set"]): row for row in out if row["split"] == "all"}
        out += predicted_rows(rules, table, holds, compound, fragments, sets, args, chosen)
    result = pd.DataFrame(out)
    if limits:
        result["reference_ppm"] = np.where(result["set"] == "vs20", "", ";".join(
            f"{name}={value:g}" for name, value in sorted(limits.items())))
    first = ["tag_id", "kind", "motif", "mode", "set", "formula_source", "split", "circular", "excluded_by_rule", "TP",
             "FP", "FN", "TN"]
    numbers = [f"{name}{suffix}{end}" for name in RATES for suffix in ("", "_compound") for end in ("", "_n", "_lo", "_hi")]
    rest = [column for column in result if column not in first + numbers]
    result = result.reindex(columns=first + numbers + rest)
    for column in result:
        if result[column].dtype == float and column.endswith("_n"):
            result[column] = result[column].astype("Int64")
    result.attrs = {}
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        handle.write(f"# rules_sha256={rules.sha256}\n")
        result.to_csv(handle, sep="\t", index=False, float_format="%.8f", quoting=csv.QUOTE_MINIMAL,
                      lineterminator="\n")
    print(len(result), "rows")


def right_by_class(text: str, right, inside, tested_on, weight, least: int) -> str:
    """`range_right_by_class` with the predicted formulas. A class with fewer than `least` drawn spectra keeps the
    value measured with library formulas (`text`): a tag that is refused there with the true formula stays refused."""
    found = dict(part.split("=") for part in (text or "").split(";") if part)
    for name in np.unique(tested_on[inside]):
        hit = inside & (tested_on == name)
        if hit.sum() >= least:
            found[name] = f"{weight[hit & right].sum() / weight[hit].sum():.4f}/{hit.sum()}"
    return ";".join(f"{name}={found[name]}" for name in sorted(found))


def predicted_condition(row, state, truth, compound, half, ce, weight, tested_on, grade, by_compound=False) -> dict:
    """The CE condition chosen with library formulas, tested on the same half with the predicted ones."""
    if by_compound:
        row = {key[5:]: value for key, value in row.items() if key.startswith("both_")}
        return {f"both_{key}": value for key, value in _predicted_condition(
            row, state, truth, compound, half, ce, weight, tested_on, grade, True).items()}
    return _predicted_condition(row, state, truth, compound, half, ce, weight, tested_on, grade, False)


def _predicted_condition(row, state, truth, compound, half, ce, weight, tested_on, grade, by_compound) -> dict:
    if "ce_condition" not in row:
        return {"ce_result": row.get("ce_result", "")}
    out = {name: row[name] for name in ("ce_condition", "ce_min", "ce_max", "ce_splits")}
    within = (state >= 0) & (ce >= row["ce_min"]) & (ce <= (row["ce_max"] or np.inf))
    out["range_right_by_class"] = right_by_class(row.get("range_right_by_class", ""), truth, within & (state > 0),
                                                 tested_on, weight, grade["min_known"])
    tested = (half == 1) & within
    inside = tested & (state > 0)
    found = share((~truth[inside]).astype(float), compound[inside], weight[inside])
    if not found:
        return {**out, "ce_result": "few"}
    enough = found["_n"] >= grade["min_known"] and found["_compound_n"] >= grade["min_compounds"]
    size = np.bincount(compound[tested], weights=weight[tested], minlength=1)[compound[tested]]
    alike = wrong_per_compound(state[tested] > 0, truth[tested], compound[tested], size, weight[tested])
    above = 1 - found[""] > grade["min_right"] and (not by_compound or 1 - alike["wrong_compound"] > grade["min_right"])
    result = "few" if not enough else "yes" if above else "no"
    return {**out, "ce_result": row["ce_result"] if result == "yes" else result, "test_wrong": found[""],
            "test_wrong_lo": found["_lo"], "test_wrong_hi": found["_hi"], "test_n": found["_n"],
            "test_compounds": found["_compound_n"], **{f"test_{key}": alike[key] for key in COMPOUND}}


def predicted_rows(rules, table, holds, compound, fragments, sets, args, chosen) -> list[dict]:
    """The formula lists with MS-FINDER's formulas. A spectrum that no formula could make fire counts with weight 1;
    the drawn ones count with 1/probability."""
    drawn = pd.read_csv(args.probability, sep="\t").set_index(["unit_key", "alignment_id"]).probability
    predicted = pd.read_parquet(args.predicted).set_index(["unit_key", "alignment_id"])
    key = pd.MultiIndex.from_frame(table[["unit_key", "alignment_id"]])
    chance = drawn.reindex(key).to_numpy()
    base = ((table.reference_adduct == table.adduct) & (table.precursor_mz < 650)).to_numpy()
    half, ce = halves(table["compound"].astype(str).to_numpy()), table.ce.to_numpy()
    tested_on = table.instrument_class.to_numpy()
    out = []
    for tag_list in rules.lists:
        if tag_list.layer != "motif" or tag_list.family != "formula":
            continue
        could = table[f"could|{tag_list.list_id}"].to_numpy()
        state = table[f"tag|{tag_list.list_id}"].to_numpy().copy()
        state[~could & (state == 1)] = 0     # fired on a library formula outside the search tolerance
        library = state.copy()
        found = predicted[f"tag|{tag_list.list_id}"].reindex(key).to_numpy()
        run = could & ~np.isnan(found)
        state[could] = -2
        state[run] = found[run].astype(int)
        weight = np.where(could, 1 / np.where(np.isnan(chance), 1, chance), 1.0)
        mode = table.adduct.isin(tag_list.adducts).to_numpy() & base
        for motif in tag_list.motifs:
            t = holds[motif].to_numpy()
            for name, mask in sets.items():
                part = mask & mode & (~could | run)
                # testable spectra of a compound in the whole set: an undrawn one is taken as with the library formula
                whole = mask & mode
                state_now = np.where(could & ~run, library, state)
                n_tested = np.bincount(compound[whole], weights=state_now[whole] >= 0, minlength=compound.max() + 1)
                row = cell(state[part], t[part], compound[part], fragments[part], weight[part],
                           np.maximum(1, n_tested)[compound[part]])
                if (tag_list.list_id, motif, name) in chosen and name != "small_not_vs20":
                    for by_compound in (False, True):
                        row.update(predicted_condition(chosen[tag_list.list_id, motif, name], state[part], t[part],
                                                       compound[part], half[part], ce[part], weight[part],
                                                       tested_on[part], rules.grade, by_compound))
                tagged = state[part] > 0
                row["drawn_TP"], row["drawn_FP"] = int((tagged & t[part]).sum()), int((tagged & ~t[part]).sum())
                out.append({"tag_id": tag_list.list_id, "kind": "motif", "motif": motif, "mode": tag_list.mode,
                            "set": name, "formula_source": "predicted", "split": "all", "circular": "", **row})
    return out


if __name__ == "__main__":
    main()
