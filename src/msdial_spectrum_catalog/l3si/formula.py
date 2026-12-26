"""Element vectors, ion masses and bounded sub-formula search for the formula-gated L3-SI lists.

The constants and conventions reproduce the WS8 Phase 2 / K2 evaluation (handback 34-35), so that a frozen list
applied here fires on the same spectra it fired on when its precision was measured:

- element masses and the electron mass of the Phase 1 stage A code;
- an item's fragment ion formula f is valid under the precursor ion formula F when 0 <= f <= F element-wise, f has
  at least one non-H atom, and its RDBE is at least -0.5;
- a candidate whose heavy-atom grid (product over non-H elements of count + 1) exceeds GRID_CAP is "capped" and
  never fires, as in K2.
"""

from __future__ import annotations

import re
import struct

ELEMENTS = ("C", "H", "N", "O", "P", "S", "F", "Cl", "Br", "I", "Si", "Na", "K", "B", "Se")
MASS = {"H": 1.00782503207, "C": 12.0, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163,
        "S": 31.97207100, "F": 18.99840322, "Cl": 34.96885268, "Br": 78.9183371, "I": 126.904473,
        "Si": 27.9769265325, "Na": 22.9897692809, "K": 38.96370668, "B": 11.0093054, "Se": 79.9165213}
ELECTRON = 0.00054857990946
PROTON = 1.007276467
GRID_CAP = 3_000_000
INDEX = {element: i for i, element in enumerate(ELEMENTS)}
H_INDEX = INDEX["H"]
EMASS = tuple(MASS[element] for element in ELEMENTS)
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
_CLEAN = re.compile(r"^(?:[A-Z][a-z]?\d*)+$")

Vector = tuple  # tuple[int, ...] over ELEMENTS


def f32(value: float) -> float:
    """Round to IEEE single precision, as the evaluation stored relative intensities and thresholds."""
    return struct.unpack("f", struct.pack("f", value))[0]


def parse_formula(text: str) -> Vector | None:
    """Element vector of a formula such as C6H12O6 or FO3S; None for an empty, malformed or unsupported one."""
    text = (text or "").strip().replace("+", "").replace("-", "")
    if not text or not _CLEAN.match(text):
        return None
    counts = [0] * len(ELEMENTS)
    for element, number in _TOKEN.findall(text):
        if element not in INDEX:
            return None
        counts[INDEX[element]] += int(number) if number else 1
    return tuple(counts)


# What the precursor type adds to the neutral formula. MS-DIAL and the public libraries spell some types differently.
ADDUCT_ATOMS = {"[M+H]+": {"H": 1}, "[M-H]-": {"H": -1}, "[M+Na]+": {"Na": 1}, "[M]+": {},
                "[M+NH4]+": {"N": 1, "H": 4}, "[M+K]+": {"K": 1}, "[M+Cl]-": {"Cl": 1},
                "[M+CHO2]-": {"C": 1, "H": 1, "O": 2}, "[M+FA-H]-": {"C": 1, "H": 1, "O": 2},
                "[M+HCOO]-": {"C": 1, "H": 1, "O": 2}, "[M+CH3COO]-": {"C": 2, "H": 3, "O": 2},
                "[M+Hac-H]-": {"C": 2, "H": 3, "O": 2}}


def ion_formula(neutral: Vector | None, adduct: str) -> Vector | None:
    """Ion formula for a precursor type of ADDUCT_ATOMS; None for another type or a negative count."""
    if neutral is None or adduct not in ADDUCT_ATOMS:
        return None
    counts = list(neutral)
    for element, n in ADDUCT_ATOMS[adduct].items():
        counts[INDEX[element]] += n
    if min(counts) < 0:
        return None
    return tuple(counts)


def subtract(a: Vector, b: Vector) -> Vector:
    return tuple(x - y for x, y in zip(a, b))


def mass(vector: Vector) -> float:
    return sum(n * m for n, m in zip(vector, EMASS))


def ion_mz(vector: Vector, mode: str) -> float:
    """m/z of a singly charged ion of this formula (electron removed in pos, added in neg)."""
    return mass(vector) - ELECTRON if mode == "pos" else mass(vector) + ELECTRON


def rdbe(vector: Vector) -> float:
    c = dict(zip(ELEMENTS, vector))
    return (1 + c["C"] + c["Si"] - (c["H"] + c["F"] + c["Cl"] + c["Br"] + c["I"] + c["Na"] + c["K"]) / 2
            + (c["N"] + c["P"] + c["B"]) / 2)


def valid_fragment(fragment: Vector, precursor: Vector) -> bool:
    if any(n < 0 or n > m for n, m in zip(fragment, precursor)):
        return False
    if sum(n for i, n in enumerate(fragment) if i != H_INDEX) <= 0:
        return False
    return rdbe(fragment) >= -0.5


def heavy_grid(vector: Vector) -> int:
    size = 1
    for i, n in enumerate(vector):
        if n and i != H_INDEX:
            size *= n + 1
    return size


def capped(vector: Vector) -> bool:
    return heavy_grid(vector) > GRID_CAP


def has_subformula(precursor: Vector, mz: float, mode: str, tol: float, require: str | None = None) -> bool:
    """True if some valid fragment ion formula f <= precursor has ion m/z within tol of mz.

    With require, f must also contain that element. This is the bounded form of the Phase 2 grid enumeration:
    heavy elements are assigned heaviest first with mass pruning, then the H count is solved.
    """
    target = mz + ELECTRON if mode == "pos" else mz - ELECTRON
    heavy = sorted((i for i, n in enumerate(precursor) if n and i != H_INDEX), key=lambda i: -EMASS[i])
    if require is not None and precursor[INDEX[require]] <= 0:
        return False
    need = INDEX[require] if require is not None else None
    h_max = precursor[H_INDEX]
    h_mass = MASS["H"]
    suffix = [0.0] * (len(heavy) + 1)
    for k in range(len(heavy) - 1, -1, -1):
        suffix[k] = suffix[k + 1] + precursor[heavy[k]] * EMASS[heavy[k]]
    counts = [0] * len(ELEMENTS)

    def leaf(heavy_mass: float) -> bool:
        if sum(counts[i] for i in heavy) <= 0:
            return False
        if need is not None and counts[need] <= 0:
            return False
        h = round((target - heavy_mass) / h_mass)
        if h < 0 or h > h_max:
            return False
        if abs(heavy_mass + h * h_mass - target) > tol:
            return False
        counts[H_INDEX] = h
        ok = rdbe(tuple(counts)) >= -0.5
        counts[H_INDEX] = 0
        return ok

    def walk(k: int, partial: float) -> bool:
        if k == len(heavy):
            return leaf(partial)
        element = heavy[k]
        unit = EMASS[element]
        for n in range(precursor[element] + 1):
            value = partial + n * unit
            if value > target + tol:
                break
            if value + suffix[k + 1] + h_max * h_mass < target - tol:
                continue
            counts[element] = n
            if walk(k + 1, value):
                counts[element] = 0
                return True
        counts[element] = 0
        return False

    return walk(0, 0.0)
