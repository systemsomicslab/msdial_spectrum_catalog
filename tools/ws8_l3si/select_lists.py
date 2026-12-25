"""Choose the `.v3` and `.v3s` lists: which literature ions are enough per motif and precursor type.

usage: python tools/ws8_l3si/select_lists.py --rules <any V2 rule file> --library <public MSP> [<MSP> ...]
           --known <known_states table> --out <new lists JSON> [--workers 8]

Tried: the ions of `literature-ions.json` and `motif-definitions.json`, and the losses of one to four sugars, alone (at
1, 10 and 50 % of the base peak) or in pairs. One stays when more than 90 % of the library spectra it marks hold the
motif in each of two halves of the compounds, with at least 15 spectra and 5 compounds with the motif per half. A list
takes them one by one, most newly found spectra first, until the next would add less than 0.3 %.

The share of right tags falls with the share of spectra that hold the motif, and a library holds far more glycosides
than a biological sample. `.v3s` lists ask for 90 % after the library's wrong tags are weighted to the prevalence among
the known spectra of the campaign; only half A of the compounds (`ce_condition.halves`) gives that number, and nothing
else is read from the campaign. The ions themselves were chosen on all compounds of the library, so half B is a clean
test of the CE condition but not of the lists: many of its compounds are in the library. The compounds that the library
does not hold (`small_not_vs20` in the rates) are.
The output holds rules made on public spectra, but the known table is private: keep both local.
"""

from __future__ import annotations

import argparse
import collections
import dataclasses
import itertools
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from build_rules_v2 import hill  # noqa: E402
from ce_condition import halves  # noqa: E402
from motif_truth import MotifTruth  # noqa: E402
from msdial_spectrum_catalog.l3si.evaluate import PRESENT, evaluate  # noqa: E402
from msdial_spectrum_catalog.l3si.formula import ELEMENTS, parse_formula  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import TagList, _parse_list, instrument_class, load_rules  # noqa: E402
from msdial_spectrum_catalog.l3si.sources import UnitSpectrum, ion_mode_token  # noqa: E402
from msdial_spectrum_catalog.parsers import read_msp  # noqa: E402

# precursor types as MS-DIAL and the libraries write them, and the neutral that leaves with every loss
GROUPS = {"pos.H": (["[M+H]+"], None), "pos.Na": (["[M+Na]+"], None), "pos.NH4": (["[M+NH4]+"], "H3N"),
          "neg.H": (["[M-H]-"], None), "neg.formate": (["[M+CHO2]-", "[M+FA-H]-", "[M+HCOO]-"], "CH2O2"),
          "neg.acetate": (["[M+CH3COO]-", "[M+Hac-H]-"], "C2H4O2")}
SUGARS = {"H": ("C6H10O5", "hexose"), "D": ("C6H10O4", "deoxyhexose"), "P": ("C5H8O4", "pentose"),
          "U": ("C6H8O6", "hexuronide")}
MOST = {"H": 4, "D": 2, "P": 2, "U": 1}
WITH = ((), ("H2O",), ("C2H2O",), ("C3H2O3",), ("H2O", "C2H2O"), ("H2O", "C3H2O3"))   # water, acetyl, malonyl
LEFT_OUT = ("glycerophosphoglycerol", "any_sulfur")   # any_sulfur follows from the formula: it has a list without one
ALL_SUGARS = ("glycosyl_any", "polyol")
MIN_RIGHT, MIN_SPECTRA, MIN_COMPOUNDS, MIN_GAIN, MIN_TRUE = 0.90, 15, 5, 0.003, 20


def add(*formulas: str) -> str:
    total: dict = {}
    for formula in formulas:
        for element, n in zip(ELEMENTS, parse_formula(formula)):
            total[element] = total.get(element, 0) + n
    return hill("".join(f"{element}{n}" for element, n in total.items() if n))


def acyl_ions() -> list[str]:
    return [f"pi:C{c}H{2 * c - 1 - 2 * d}O2" for c in range(12, 27) for d in range(7)
            if 2 * c - 1 - 2 * d >= c + 5 and (d == 0 or c >= 14)]


def pool(definitions: dict, literature: dict) -> dict:
    """{(motif, group): {(kind, formula): whether 10 and 50 % are tried too}}"""
    found: dict = {}

    def put(motif, group, kind, formula, levels=True):
        extra = GROUPS[group][1]
        formula = add(formula, extra) if kind == "nl" and extra else hill(formula)
        found.setdefault((motif, group), {}).setdefault((kind, formula), levels)

    ions = literature["sugar_ions"]
    for group in GROUPS:
        mode = group[:3]
        for n in range(1, 5):
            for sugars in itertools.combinations_with_replacement("HDPU", n):
                if any(sugars.count(s) > most for s, most in MOST.items()):
                    continue
                for extra in WITH:
                    if n > 2 and extra not in ((), ("H2O",)):
                        continue
                    for motif in sorted({SUGARS[s][1] for s in sugars} | set(ALL_SUGARS)):
                        put(motif, group, "nl", add(*(SUGARS[s][0] for s in sugars), *extra), n == 1)
        for table in (ions[mode], ions["sodiated"] if group == "pos.Na" else {}):
            for motif, formulas in table.items():
                for formula in formulas:
                    for name in (motif, *ALL_SUGARS):
                        put(name, group, "pi", formula)
        for formula in literature["cross_ring_losses"]:
            for name in ("hexose", *ALL_SUGARS):
                put(name, group, "nl", formula)
    for motif, definition in definitions.items():
        for group, part in itertools.product(GROUPS, ("block", "support")):
            for item in definition.get(part, {}).get(group[:3], []):
                put(motif, group, *item.split(":"))
    for motif, groups in literature["head_groups"].items():
        for group, items in groups.items():
            for item in items:
                put(motif, group, *item.split(":"))
    for item in acyl_ions():
        for group in ("neg.H", "neg.formate", "neg.acetate"):
            put("fatty_acyl_ester", group, *item.split(":"), False)
    return {key: items for key, items in found.items() if key[0] not in LEFT_OUT}


def one_item_lists(tried: dict) -> list[TagList]:
    keys = {}
    for (motif, group), items in tried.items():
        for (kind, formula), levels in items.items():
            for level in (0.01, 0.1, 0.5) if levels and motif != "fatty_acyl_ester" else (0.01,):
                keys.setdefault((group, kind, formula, level), motif)
    return [_parse_list({"list_id": "|".join(map(str, key)), "tag": motif, "family": "formula", "mode": key[0][:3],
                         "adducts": GROUPS[key[0]][0], "gate": "K1", "layer": "signal",
                         "rules": [{"items": [[key[1], key[2]]], "r": key[3]}]}) for key, motif in keys.items()]


_RULES = None


def _start(rules_path, lists):
    global _RULES
    _RULES = dataclasses.replace(load_rules(rules_path), lists=tuple(lists))


def _tag(batch):
    rows, states = [], []
    for fields, peaks in batch:
        mode, peaks = ion_mode_token(fields.get("IONMODE", "")), [(mz, i) for mz, i in peaks if i > 0 and mz > 0]
        formula = parse_formula(fields.get("FORMULA", ""))
        try:
            precursor = float(fields["PRECURSORMZ"])
        except (KeyError, ValueError):
            continue
        if not peaks or not fields.get("SMILES") or not mode:
            continue
        adduct = fields.get("PRECURSORTYPE", "").strip()
        item = UnitSpectrum(0, mode, precursor, adduct, peaks, "library", formula, formula is not None)
        found = evaluate(_RULES, item, instrument_class(fields.get("INSTRUMENTTYPE")), "library",
                         [formula] if formula is not None else None, None)
        rows.append((adduct, (fields.get("INCHIKEY") or fields.get("NAME", ""))[:14], fields["SMILES"]))
        states.append([x.list_id in found and found[x.list_id].state == PRESENT for x in _RULES.lists])
    return rows, np.array(states, bool)


def tag_library(files: list, rules_path: Path, lists: list, workers: int):
    def batches():
        for path in files:
            records = ((record.fields, record.peaks) for record in read_msp(path))
            while batch := list(itertools.islice(records, 2000)):
                yield batch
    rows, states, waiting = [], [], collections.deque()
    with ProcessPoolExecutor(workers, initializer=_start, initargs=(rules_path, lists)) as executor:
        source = batches()
        for batch in itertools.islice(source, 3 * workers):
            waiting.append(executor.submit(_tag, batch))
        while waiting:
            found, state = waiting.popleft().result()
            rows += found
            if len(found):
                states.append(state)
            for batch in itertools.islice(source, 1):
                waiting.append(executor.submit(_tag, batch))
    return pd.DataFrame(rows, columns=("adduct", "compound", "smiles")), np.vstack(states)


def holds(smiles: pd.Series, truth: MotifTruth) -> np.ndarray:
    """1, 0 or -1 (no readable structure) per spectrum and motif."""
    code, unique = pd.factorize(smiles)
    return np.array([[-1] * len(truth.motifs) if row is None else row for row in map(truth, unique)], int)[code]


def choose(hits: dict, true: np.ndarray, compound: np.ndarray, half: np.ndarray, weight: float) -> list:
    """[(items, tagged, share right in the library, newly found)] of one list."""
    def good(hit):
        for part in (0, 1):
            mask = hit & (half == part)
            n, right = mask.sum(), (mask & true).sum()
            if n < MIN_SPECTRA or len(np.unique(compound[mask & true])) < MIN_COMPOUNDS \
                    or right / (right + weight * (n - right)) <= MIN_RIGHT:
                return False
        return True

    hits = {key: hit for key, hit in hits.items() if hit.sum() >= 2 * MIN_SPECTRA}
    kept = {(key,): hit for key, hit in hits.items() if good(hit)}
    for a, b in itertools.combinations([key for key in hits if (key,) not in kept and key[2] == 0.01], 2):
        both = hits[a] & hits[b]
        if good(both):
            kept[a, b] = both
    found, chosen = np.zeros(len(true), bool), []
    while kept:
        items, hit = max(kept.items(), key=lambda kv: ((kv[1] & true & ~found).sum(), -len(kv[0])))
        gain = int((hit & true & ~found).sum())
        if gain < max(3, MIN_GAIN * true.sum()):
            break
        chosen.append((items, int(hit.sum()), round(float((hit & true).sum() / hit.sum()), 3), gain))
        found |= hit
        del kept[items]
    return chosen


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rules", required=True, type=Path, help="for the tolerances only")
    parser.add_argument("--library", required=True, nargs="+", type=Path)
    parser.add_argument("--known", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    tried = pool(json.loads((HERE / "motif-definitions.json").read_text(encoding="utf-8"))["motifs"],
                 json.loads((HERE / "literature-ions.json").read_text(encoding="utf-8")))
    lists = one_item_lists(tried)
    column = {tuple(item.list_id.split("|")): i for i, item in enumerate(lists)}
    library, states = tag_library(args.library, args.rules, lists, args.workers)
    truth = MotifTruth()
    known = pd.read_parquet(args.known, columns=["tier", "adduct", "compound", "smiles"])
    known = known[(known.tier != "LBM2").to_numpy() & (halves(known.compound.to_numpy()) == 0)]
    in_library, in_known = holds(library.smiles, truth), holds(known.smiles, truth)
    half = halves(library.compound.to_numpy())
    compound = pd.factorize(library.compound)[0]
    out = []
    for motif, group in sorted(tried):
        at = truth.motifs.index(motif)
        base = library.adduct.isin(GROUPS[group][0]).to_numpy() & (in_library[:, at] >= 0)
        true = in_library[base, at] == 1
        if len(np.unique(compound[base][true])) < 2 * MIN_COMPOUNDS:
            continue
        hits = {(kind, formula, level): states[base, column[group, kind, formula, str(level)]]
                for kind, formula in tried[motif, group] for level in (0.01, 0.1, 0.5)
                if (group, kind, formula, str(level)) in column}
        seen = in_known[known.adduct.isin(GROUPS[group][0]).to_numpy(), at]
        seen = seen[seen >= 0]
        p, q = seen.mean() if len(seen) else 0.0, true.mean()
        weights = [("v3", 1.0)]
        if seen.sum() >= MIN_TRUE:
            weights.append(("v3s", max(1.0, (1 - p) / p / ((1 - q) / q))))
        before = None
        for version, weight in weights:
            chosen = choose(hits, true, compound[base], half[base], weight)
            rules = [{"items": [[kind, formula] for kind, formula, _ in items], "r": items[0][2]}
                     for items, *_ in chosen]
            if not rules or sorted(map(json.dumps, rules)) == before:
                continue
            before = sorted(map(json.dumps, rules))
            out.append({"motif": motif, "group": group, "mode": group[:3], "precursor_types": GROUPS[group][0],
                        "version": version, "weight": round(weight, 2), "rules": rules,
                        "library": [chosen_one[1:] for chosen_one in chosen]})
    out.sort(key=lambda item: item["version"])
    args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(len(lists), "ions and losses tried,", len(library), "library spectra,", len(out), "lists")


if __name__ == "__main__":
    main()
