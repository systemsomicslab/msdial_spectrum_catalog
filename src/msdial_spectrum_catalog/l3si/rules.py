"""The frozen L3-SI rule file: lists, tolerances, the K rule, decoy shifts and the emission bar.

The file is JSON and local-only (its lists come from private evaluation data); runs identify it by sha256.
Two list families exist:

- ``formula`` lists (K2 / Phase 2): items are fragment-ion formulas (``pi``) or neutral-loss formulas (``nl``),
  evaluated under each of the spectrum's top-K precursor formula candidates; ``gate`` is ``K_A`` (K from the
  neutral-mass bin) or ``K1``.
- ``mass`` lists (WS8-P3 lipid tags): items are product-ion m/z (``ion``) or loss masses (``nl``) with fixed
  windows, and no formula gate.

A rule has one or two items; the first must reach relative intensity r, the second 0.01.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

from .formula import ADDUCT_ATOMS, INDEX, Vector, parse_formula

SECOND_ITEM_MIN = 0.01
ISOTOPE_SHIFTS = ((1.003355, "C"), (1.995796, "S"), (1.997050, "Cl"), (2.006710, "C"))
H_SHIFT = 1.007825
FAMILIES = ("formula", "mass")


class RuleFileError(ValueError):
    pass


@dataclass(frozen=True)
class Rule:
    items: tuple            # ((kind, value), ...): kind pi|nl with a Vector (formula) or ion|nl with a float (mass)
    r: float
    polarity: str = "any"   # mass lists only: any|POS|NEG
    text: str = ""


@dataclass(frozen=True)
class TagList:
    list_id: str
    tag: str
    name: str
    family: str
    mode: str | None        # formula lists: pos|neg; mass lists: None (polarity per rule)
    adducts: tuple
    gate: str               # K_A|K1 for formula lists; none for mass lists
    rules: tuple
    measured: dict
    provisional: bool
    windows: dict = field(default_factory=dict)
    layer: str = "motif"    # V2: motif (a rule list) or signal (one product ion or neutral loss)
    motifs: tuple = ()      # V2: the motifs it is tested against; the first one names the tag
    info: dict = field(default_factory=dict)   # V2: formula, source and other descriptive fields for the dictionary


@dataclass(frozen=True)
class RuleSet:
    version: str
    sha256: str
    formula_tolerance: dict
    k_bins: tuple
    k_values: tuple
    precursor_exclusion_da: float
    decoy_shifts: tuple
    emission: dict
    lists: tuple
    grade: dict = field(default_factory=dict)     # V2: min_right, min_known, min_compounds, min_splits, by_compound,
                                                  # withheld (see _check_withheld)
    motifs: dict = field(default_factory=dict)    # V2: {motif: {name, short, smarts}}
    left_out: tuple = ()                          # V2: tags that have no rule, with the reason

    def k_for(self, gate: str, neutral_mass: float) -> int:
        if gate == "K1":
            return 1
        if gate != "K_A":
            raise RuleFileError(f"unknown gate {gate}")
        k = self.k_values[0]
        for edge, value in zip(self.k_bins, self.k_values):
            if neutral_mass >= edge:
                k = value
        return k


def _rule_text(items, r, polarity) -> str:
    parts = " & ".join(f"{kind}:{value}" for kind, value in items)
    return f"[{parts} r>={r:g}{'' if polarity == 'any' else ' ' + polarity}]"


def _parse_list(raw: dict) -> TagList:
    family = raw.get("family")
    if family not in FAMILIES:
        raise RuleFileError(f"{raw.get('list_id')}: family must be one of {FAMILIES}")
    rules = []
    for rule in raw["rules"]:
        items = []
        if not 1 <= len(rule["items"]) <= 2:
            raise RuleFileError(f"{raw['list_id']}: a rule has one or two items")
        for kind, value in rule["items"]:
            if family == "formula":
                if kind not in ("pi", "nl"):
                    raise RuleFileError(f"{raw['list_id']}: formula items are pi or nl, not {kind}")
                vector = parse_formula(value)
                if vector is None:
                    raise RuleFileError(f"{raw['list_id']}: bad formula {value!r}")
                items.append((kind, vector, value))
            else:
                if kind not in ("ion", "nl"):
                    raise RuleFileError(f"{raw['list_id']}: mass items are ion or nl, not {kind}")
                items.append((kind, float(value), value))
        polarity = rule.get("polarity", "any")
        if polarity not in ("any", "POS", "NEG"):
            raise RuleFileError(f"{raw['list_id']}: polarity is any, POS or NEG")
        text = _rule_text([(k, label) for k, _, label in items], float(rule["r"]), polarity)
        rules.append(Rule(tuple((k, v) for k, v, _ in items), float(rule["r"]), polarity, text))
    if family == "formula" and raw.get("mode") not in ("pos", "neg"):
        raise RuleFileError(f"{raw['list_id']}: a formula list needs mode pos or neg")
    if family == "formula" and raw.get("gate") not in ("K_A", "K1"):
        raise RuleFileError(f"{raw['list_id']}: a formula list needs gate K_A or K1")
    allowed = set(ADDUCT_ATOMS) if raw.get("gate") == "K1" else {"[M+H]+", "[M-H]-"}
    if family == "formula" and (not raw.get("adducts") or set(raw["adducts"]) - allowed):
        raise RuleFileError(f"{raw['list_id']}: formula lists take [M+H]+ or [M-H]- (the K rule bins on the "
                            "protonated or deprotonated neutral mass); with gate K1 also the other types of "
                            "formula.ADDUCT_ATOMS")
    if raw.get("layer", "motif") not in ("motif", "signal"):
        raise RuleFileError(f"{raw['list_id']}: layer is motif or signal")
    if family == "mass" and not {"ion_da", "loss_da", "loss_ppm"} <= set(raw.get("windows", {})):
        raise RuleFileError(f"{raw['list_id']}: a mass list needs windows ion_da, loss_da and loss_ppm")
    return TagList(list_id=raw["list_id"], tag=raw["tag"], name=raw.get("name", raw["tag"]), family=family,
                   mode=raw.get("mode"), adducts=tuple(raw.get("adducts", ())), gate=raw.get("gate", "none"),
                   rules=tuple(rules), measured=dict(raw.get("measured", {})),
                   provisional=bool(raw.get("provisional", False)), windows=dict(raw.get("windows", {})),
                   layer=raw.get("layer", "motif"), motifs=tuple(raw.get("motifs", ())) or (raw["tag"],),
                   info=dict(raw.get("info", {})))


GRADE_REASONS = ("above_line", "too_few_known_cases", "below_line", "unstable_ce_condition", "no_ce",
                 "outside_ce_condition", "below_line_on_this_instrument", "below_line_for_lipids",
                 "ion_demanded_by_lipid_rule")
WITHHELD_SOURCES = ("library", "predicted", "none")
_WITHHELD_KEYS = {"reason", "note", "elements", "motifs", "modes", "formula_sources"}


def _check_withheld(entries, motifs: set) -> None:
    """`grade.withheld` names groups of tags whose measured error rate does not hold, so that they keep their tag but
    not the name. Each entry has a `reason` (written as grade_reason), a `note` for the reader, and at least one of
    `elements` (any of them in the first formula of the spectrum or in the one the tag used) and `motifs`. `modes` and
    `formula_sources` (of the spectrum) limit it further. All conditions of an entry must hold."""
    if not isinstance(entries, list):
        raise RuleFileError("grade.withheld is a list")
    seen: set = set()
    for entry in entries:
        if not isinstance(entry, dict) or set(entry) - _WITHHELD_KEYS:
            raise RuleFileError(f"an entry of grade.withheld takes only {', '.join(sorted(_WITHHELD_KEYS))}")
        if not entry.get("reason") or not entry.get("note"):
            raise RuleFileError("an entry of grade.withheld needs a reason and a note")
        name = entry["reason"]
        if name in GRADE_REASONS or name in seen:
            raise RuleFileError(f"withheld {name}: the reason is used already")
        seen.add(name)
        if not entry.get("elements") and not entry.get("motifs"):
            raise RuleFileError(f"withheld {name}: needs elements or motifs")
        for key, allowed in (("elements", set(INDEX)), ("motifs", motifs), ("modes", {"pos", "neg"}),
                             ("formula_sources", set(WITHHELD_SOURCES))):
            if key in entry and (not isinstance(entry[key], list) or not entry[key] or set(entry[key]) - allowed):
                raise RuleFileError(f"withheld {name}: {key} is a list of {', '.join(sorted(allowed))}")


def load_rules(path: Path) -> RuleSet:
    data = path.read_bytes()
    raw = json.loads(data.decode("utf-8"))
    if not str(raw.get("rules_version", "")).startswith("l3si-rules-"):
        raise RuleFileError("not an L3-SI rule file (rules_version)")
    lists = tuple(_parse_list(item) for item in raw["lists"])
    ids = [item.list_id for item in lists]
    if len(set(ids)) != len(ids):
        raise RuleFileError("list_id values must be unique")
    k_rule = raw["k_rule"]
    if len(k_rule["bins"]) != len(k_rule["k"]) or list(k_rule["bins"]) != sorted(k_rule["bins"]):
        raise RuleFileError("k_rule bins and k must align, bins ascending")
    shifts = tuple(float(s) for s in raw["decoy_shifts"])
    if not shifts or any(abs(s) < 2.5 for s in shifts):
        raise RuleFileError("decoy shifts must be non-empty and at least 3 Da from zero")
    emission = dict(raw["emission"])
    for key in ("min_precision", "max_fdr", "min_fired"):
        if key not in emission:
            raise RuleFileError(f"emission.{key} is required")
    grade = dict(raw.get("grade", {}))
    if grade and not {"min_right", "min_known", "min_compounds", "min_splits"} <= set(grade):
        raise RuleFileError("grade needs min_right, min_known, min_compounds and min_splits")
    _check_withheld(grade.get("withheld", []), {motif for item in lists for motif in item.motifs})
    return RuleSet(version=raw["rules_version"], sha256=hashlib.sha256(data).hexdigest(),
                   formula_tolerance={k: (float(v["T_mda"]), float(v["R_ppm"]))
                                      for k, v in raw["formula_tolerance"].items()},
                   k_bins=tuple(float(b) for b in k_rule["bins"]), k_values=tuple(int(k) for k in k_rule["k"]),
                   precursor_exclusion_da=float(raw.get("precursor_exclusion_da", 0.020)),
                   decoy_shifts=shifts, emission=emission, lists=lists, grade=grade,
                   motifs=dict(raw.get("motifs", {})), left_out=tuple(raw.get("left_out", ())))


_QTOF_NAMES = ("LCMS-9030", "LCMS-9050", "LCMS 9030", "LCMS 9050", "6545", "6546", "6550", "6530", "6540",
               "XEVO G2", "XEVO G3", "XEVO-G2", "XEVO-G3", "SYNAPT", "IMPACT", "MAXIS", "COMPACT", "TRIPLETOF", "X500")
_ORBITRAP_NAMES = ("ORBITRAP", "FT", "Q EXACTIVE", "Q-EXACTIVE", "QEXACTIVE", "EXPLORIS", "ASTRAL", "SOLARIX")


def instrument_class(text: str | None) -> str:
    """Tolerance class of an instrument description.

    K2 binned VS20 INSTRUMENTTYPE values: 'TOF' first (so ZenoTOF is QTOF-type), then ORBITRAP, FT, Q EXACTIVE or
    Q-EXACTIVE, else 'other'; that order and those substrings are kept so the K2 bins are reproduced. Campaign
    descriptions name models instead ('Shimadzu, LCMS-9030', 'Agilent ... 6546 QTOF'), so V1 adds known Q-TOF and
    Orbitrap model names, checked in the same order.
    """
    upper = (text or "").upper()
    if "TOF" in upper or any(name in upper for name in _QTOF_NAMES):
        return "QTOF-type"
    if any(name in upper for name in _ORBITRAP_NAMES):
        return "Orbitrap/FT"
    return "other"


# Instruments with a linear ion trap beside the Orbitrap or FT cell: the model does not say which one measured MS/MS.
_TRAP_HYBRID_NAMES = ("LTQ", "FUSION", "LUMOS", "ID-X", "IQ-X", "TRIBRID", "ECLIPSE", "ASCEND", "VELOS", "ELITE")
_TRAP_FREE_FT_NAMES = ("Q EXACTIVE", "Q-EXACTIVE", "QEXACTIVE", "EXPLORIS", "ASTRAL", "SOLARIX")


def _named_analyser(text: str) -> str | None:
    """MS/MS analyser one instrument text stands for; None when it names no model ("Agilent instrument model")."""
    upper = text.strip().upper()
    if not upper or upper.endswith("INSTRUMENT MODEL"):
        return None
    if any(name in upper for name in _TRAP_HYBRID_NAMES):
        return "unknown"
    tof = instrument_class(upper) == "QTOF-type" or "TIMEOFFLIGHT" in upper or "TIME-OF-FLIGHT" in upper
    ft = any(name in upper for name in _TRAP_FREE_FT_NAMES)
    if tof == ft:   # neither is known, or the text names both
        return "unknown"
    return "TOF" if tof else "Orbitrap/FT"


def ms2_analyser(header_models, declared: str | None) -> str:
    """"TOF" or "Orbitrap/FT" when the instrument can measure MS/MS only there, else "unknown".

    Reads the models of the raw file headers, and the declared instrument only when no header names a model. A model
    is no record of the scans: an ion-trap hybrid stays "unknown", because it may have measured MS/MS in the trap,
    where a fragment mass is too coarse for the formula lists. So does every model that is not known here.
    """
    found = {_named_analyser(model) for model in header_models} - {None}
    if not found:
        found = {_named_analyser(declared or "")} - {None}
    return found.pop() if len(found) == 1 else "unknown"
