"""Apply one frozen L3-SI list, and its mass-shifted decoys, to one spectrum.

Formula lists reproduce the K2 decision (handback 35): candidates are walked in rank order, an item is present
under candidate F when a peak outside the precursor window and not an isotope of a stronger peak matches its fragment
ion formula within the instrument tolerance, and the spectrum fires when the first candidate under which some rule
fires has rank <= K. Mass lists reproduce the WS8-P3 lipid deployment (handback 43): fixed ion and loss windows,
no formula gate.

Decoys shift every item of the list by the same integer mass. A formula decoy item is present under F when a peak
within tolerance of the real item's theoretical m/z under F, moved by the shift, is not excluded as a precursor or
isotope peak and is explained by some valid sub-formula of F (Phase 2's decoy convention, with the top-K candidates in
place of the true formula); thresholds are compared exactly as for real items. A mass decoy item uses the list's own
windows. A shift is not used for a list when it moves one of its items to where the two windows could overlap.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass, field

from .formula import Vector, capped, f32, has_subformula, ion_mz, mass, subtract, valid_fragment
from .rules import H_SHIFT, ISOTOPE_SHIFTS, SECOND_ITEM_MIN, TagList

LOSS_INDEX_MIN = 1.5      # lipid deployment indexed only peaks with precursor - m/z > 1.5
LOSS_PPM_MASS_CAP = 2500.0
FORMULA_LANDING_DA = 2 * 14e-6 * 2000   # 0.056 Da


@dataclass
class Spectrum:
    peaks: list                # [(mz, intensity)] with intensity > 0
    precursor_mz: float
    mode: str                  # pos|neg
    rel32: list = field(default_factory=list)
    rel64: list = field(default_factory=list)
    mzs: list = field(default_factory=list)

    def __post_init__(self):
        self.peaks = sorted(self.peaks)
        self.mzs = [mz for mz, _ in self.peaks]
        top = max((i for _, i in self.peaks), default=0.0)
        self.rel64 = [i / top if top > 0 else 0.0 for _, i in self.peaks]
        self.rel32 = [f32(r) for r in self.rel64]


@dataclass
class Fire:
    fired: bool
    rank: int | None = None          # 1-based candidate rank that fired (formula lists)
    rule_index: int | None = None    # 0-based index of the first rule that fired
    matched: tuple = ()              # ((item label, peak m/z, rel), ...)


def nominal_mass(peaks) -> bool:
    """Phase 2 dropped a spectrum whose every m/z sits within 0.001 of an integer."""
    return bool(peaks) and all(abs(mz - round(mz)) <= 0.001 for mz, _ in peaks)


class FormulaContext:
    """One spectrum under one formula list: tolerances, precursor window and per-candidate caches."""

    def __init__(self, spectrum: Spectrum, tolerance: tuple, precursor_exclusion: float):
        self.s = spectrum
        t_mda, r_ppm = tolerance
        self.tol = [max(t_mda / 1000.0, r_ppm * 1e-6 * mz) for mz, _ in spectrum.peaks]
        self.usable = [abs(mz - spectrum.precursor_mz) >= precursor_exclusion for mz, _ in spectrum.peaks]
        self.maxtol = max(self.tol, default=0.0)
        self._isotope: dict = {}
        self._explained: dict = {}

    def explained(self, cand_index: int, precursor: Vector, peak: int, require: str | None = None) -> bool:
        key = (precursor, peak, require)   # keyed on the formula: lists may differ in their candidates
        if key not in self._explained:
            mz = self.s.peaks[peak][0]
            self._explained[key] = has_subformula(precursor, mz, self.s.mode, self.tol[peak], require)
        return self._explained[key]

    def isotope(self, cand_index: int, precursor: Vector, peak: int) -> bool:
        """Phase 2 isotope exclusion: a stronger peak d below, explained by a sub-formula holding the element."""
        key = (precursor, peak)
        if key in self._isotope:
            return self._isotope[key]
        peaks, rel = self.s.peaks, self.s.rel64
        mz_a, tol_a = peaks[peak][0], self.tol[peak]
        result = False
        mzs = self.s.mzs
        for other in range(bisect_left(mzs, mz_a - 2.01 - tol_a), bisect_right(mzs, mz_a - 1.0 + tol_a)):
            mz_j = mzs[other]
            if other == peak or not self.usable[other] or rel[other] < 1.5 * rel[peak]:
                continue
            for shift, element in ISOTOPE_SHIFTS:
                if abs(mz_j - (mz_a - shift)) > tol_a:
                    continue
                if shift == ISOTOPE_SHIFTS[0][0]:
                    delta = mz_a - mz_j
                    if not abs(delta - shift) < abs(delta - H_SHIFT):
                        continue
                if self.explained(cand_index, precursor, other, element):
                    result = True
                    break
            if result:
                break
        self._isotope[key] = result
        return result

    def item_rel(self, cand_index: int, precursor: Vector, kind: str, formula: Vector):
        """(best float32 rel, peak m/z) of a real item under this candidate, or (None, None)."""
        fragment = formula if kind == "pi" else subtract(precursor, formula)
        if not valid_fragment(fragment, precursor):
            return None, None
        target = ion_mz(fragment, self.s.mode)
        best, where = None, None
        mzs = self.s.mzs
        for k in range(bisect_left(mzs, target - self.maxtol - 1e-9), bisect_right(mzs, target + self.maxtol + 1e-9)):
            mz = mzs[k]
            if not self.usable[k]:
                continue
            if f32(abs(mz - target) * 1000.0) > f32(self.tol[k] * 1000.0):
                continue
            if self.isotope(cand_index, precursor, k):
                continue
            if best is None or self.s.rel32[k] > best:
                best, where = self.s.rel32[k], mz
        return best, where

    def decoy_rel(self, cand_index: int, precursor: Vector, kind: str, formula: Vector, shift: float):
        """Best float32 rel at the shifted target among peaks explained by a sub-formula of the candidate.

        The target is the real item's theoretical m/z under this candidate moved by the shift (for a loss, from the
        candidate's theoretical precursor m/z, as the real item is), and peaks are tested exactly as real items are.
        """
        if kind == "pi":
            target = ion_mz(formula, self.s.mode) + shift
        else:
            target = ion_mz(precursor, self.s.mode) - (mass(formula) + shift)
        best = None
        mzs = self.s.mzs
        for k in range(bisect_left(mzs, target - self.maxtol - 1e-9), bisect_right(mzs, target + self.maxtol + 1e-9)):
            mz = mzs[k]
            if not self.usable[k] or f32(abs(mz - target) * 1000.0) > f32(self.tol[k] * 1000.0):
                continue
            if self.isotope(cand_index, precursor, k) or not self.explained(cand_index, precursor, k):
                continue
            if best is None or self.s.rel32[k] > best:
                best = self.s.rel32[k]
        return best


def _rule_passes(rels, r):
    if rels[0] is None or rels[0] < f32(r):
        return False
    return all(v is not None and v >= f32(SECOND_ITEM_MIN) for v in rels[1:])


def fire_formula(tag_list: TagList, context: FormulaContext, candidates: list, k: int) -> Fire:
    """First candidate (rank order, None slots and capped candidates consume ranks) under which a rule fires."""
    for index, precursor in enumerate(candidates[:k]):
        if precursor is None or capped(precursor):
            continue
        for rule_index, rule in enumerate(tag_list.rules):
            found = [context.item_rel(index, precursor, kind, formula) for kind, formula in rule.items]
            if _rule_passes([rel for rel, _ in found], rule.r):
                matched = tuple((f"{kind}:{label}", round(mz, 5), round(rel, 4))
                                for (kind, label), (rel, mz) in zip(_labels(rule), found))
                return Fire(True, index + 1, rule_index, matched)
    return Fire(False)


def _labels(rule):
    # rule.text is "[kind:label & kind:label r>=x ...]": recover the printed labels for the matched report
    inner = rule.text[1:-1].split(" r>=")[0]
    return [tuple(part.split(":", 1)) for part in inner.split(" & ")]


def usable_formula_shifts(tag_list: TagList, shifts, landing: float = FORMULA_LANDING_DA) -> tuple:
    """Shifts that do not move an item within `landing` of another item of the same kind in the list.

    `landing` is twice the widest formula tolerance (14 ppm at m/z 2000), so a decoy window never overlaps a real
    item's window.
    """
    masses = {kind: [mass(formula) for rule in tag_list.rules for k2, formula in rule.items if k2 == kind]
              for kind in ("pi", "nl")}
    kept = []
    for shift in shifts:
        if any(abs(m + shift - other) <= landing for kind in masses for m in masses[kind]
               for other in masses[kind]):
            continue
        kept.append(shift)
    return tuple(kept)


def decoy_formula(tag_list: TagList, context: FormulaContext, candidates: list, k: int, shift: float) -> bool:
    for index, precursor in enumerate(candidates[:k]):
        if precursor is None or capped(precursor):
            continue
        for rule in tag_list.rules:
            rels = [context.decoy_rel(index, precursor, kind, formula, shift) for kind, formula in rule.items]
            if _rule_passes(rels, rule.r):
                return True
    return False


# ------------------------------------------------------------------------------------------------ mass lists

def _mass_item_rel(spectrum: Spectrum, kind: str, value: float, windows: dict):
    best, where = None, None
    mzs = spectrum.mzs
    if kind == "ion":
        window = windows["ion_da"]
        for k in range(bisect_left(mzs, value - window - 1e-9), bisect_right(mzs, value + window + 1e-9)):
            mz = mzs[k]
            if abs(mz - value) <= window and (best is None or spectrum.rel32[k] > best):
                best, where = spectrum.rel32[k], mz
        return best, where
    precursor = spectrum.precursor_mz
    window = windows["loss_da"] + windows["loss_ppm"] * 1e-6 * min(precursor, LOSS_PPM_MASS_CAP)
    centre = precursor - value
    for k in range(bisect_left(mzs, centre - window - 1e-9), bisect_right(mzs, centre + window + 1e-9)):
        mz = mzs[k]
        loss = precursor - mz
        if loss <= LOSS_INDEX_MIN or abs(loss - value) > window:
            continue
        if best is None or spectrum.rel32[k] > best:
            best, where = spectrum.rel32[k], mz
    return best, where


def _polarity_ok(rule, spectrum: Spectrum) -> bool:
    return rule.polarity == "any" or (rule.polarity == "POS") == (spectrum.mode == "pos")


def fire_mass(tag_list: TagList, spectrum: Spectrum) -> Fire:
    for rule_index, rule in enumerate(tag_list.rules):
        if not _polarity_ok(rule, spectrum):
            continue
        found = [_mass_item_rel(spectrum, kind, value, tag_list.windows) for kind, value in rule.items]
        if _rule_passes([rel for rel, _ in found], rule.r):
            matched = tuple((f"{kind}:{label}", round(mz, 5), round(rel, 4))
                            for (kind, label), (rel, mz) in zip(_labels(rule), found))
            return Fire(True, None, rule_index, matched)
    return Fire(False)


def mass_landing(tag_list: TagList) -> float:
    """Twice the widest window of a mass list (the loss window at the capped precursor mass)."""
    w = tag_list.windows
    return 2 * max(w["ion_da"], w["loss_da"] + w["loss_ppm"] * 1e-6 * LOSS_PPM_MASS_CAP)


def usable_mass_shifts(tag_list: TagList, shifts) -> tuple:
    """Shifts that do not move an item to where its window would overlap another item's window."""
    landing = mass_landing(tag_list)
    values = {kind: [value for rule in tag_list.rules for k2, value in rule.items if k2 == kind]
              for kind in ("ion", "nl")}
    kept = []
    for shift in shifts:
        if any(abs(v + shift - other) <= landing for kind in values for v in values[kind]
               for other in values[kind]):
            continue
        kept.append(shift)
    return tuple(kept)


def decoy_mass(tag_list: TagList, spectrum: Spectrum, shift: float) -> bool:
    for rule in tag_list.rules:
        if not _polarity_ok(rule, spectrum):
            continue
        rels = [_mass_item_rel(spectrum, kind, value + shift, tag_list.windows)[0] for kind, value in rule.items]
        if _rule_passes(rels, rule.r):
            return True
    return False
