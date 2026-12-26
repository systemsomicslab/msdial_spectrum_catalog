"""Mass error of the library reference of each known spectrum, after the shift of its run.

MS-DIAL takes a library match when the precursor lies within a fixed window (0.01 Da in the campaign). At m/z 250 that
is 40 ppm, so a part of the matches are other compounds that happen to lie in the window. They look like wrong tags, and
like wrong formulas of MS-FINDER, although the reference is what is wrong. `measure_rates.py --max-mass-error` leaves
out the spectra whose reference is farther away than the instrument can be.

The m/z expected is the reference's formula with its precursor type. The shift of a run is the place where most of its
errors lie close together (`run_shift`), not their median: far references would pull a median.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from msdial_spectrum_catalog.l3si.formula import ELECTRON, mass, parse_formula  # noqa: E402

GROUPS = {"ACN": "C2H3N", "FA": "CH2O2", "Hac": "C2H4O2", "HAc": "C2H4O2"}
ISOTOPE = 1.0033548
MIN_RUN = 20        # known spectra a run needs for a shift of its own; else 0
FARTHEST = 20.0     # ppm; a shift is searched within this
_TYPE = re.compile(r"\[(\d*)M((?:[+-]\d*[A-Za-z][A-Za-z0-9]*)*)\](\d*)([+-])")
_PART = re.compile(r"([+-])(\d*)([A-Za-z][A-Za-z0-9]*)")


def reference_mz(formula: str, precursor_type: str) -> float:
    """m/z of a neutral formula with any precursor type such as [2M+H]+, [M-H2O+H]+ or [M-2H]2-; NaN if unreadable."""
    neutral, shape = parse_formula(formula), _TYPE.fullmatch(precursor_type or "")
    if neutral is None or shape is None:
        return float("nan")
    total = int(shape[1] or 1) * mass(neutral)
    for sign, count, group in _PART.findall(shape[2]):
        if group == "i":
            each = ISOTOPE
        else:
            atoms = parse_formula(GROUPS.get(group, group))
            if atoms is None:
                return float("nan")
            each = mass(atoms)
        total += (1 if sign == "+" else -1) * int(count or 1) * each
    charge = int(shape[3] or 1)
    return (total - (charge if shape[4] == "+" else -charge) * ELECTRON) / charge


def run_shift(errors: np.ndarray, half_width: float) -> float:
    """Median error inside the window of +-half_width ppm that holds the most spectra; 0 for a run with few."""
    near = np.sort(errors[np.abs(errors) <= FARTHEST + half_width])
    if len(near) < MIN_RUN:
        return 0.0
    centres = np.arange(-FARTHEST, FARTHEST + 0.05, 0.1)
    low = np.searchsorted(near, centres - half_width, "left")
    high = np.searchsorted(near, centres + half_width, "right")
    best = np.flatnonzero(high - low == (high - low).max())
    at = best[np.abs(centres[best]).argmin()]
    return float(np.median(near[low[at]:high[at]]))


def mass_error(table, limits: dict) -> np.ndarray:
    """Error in ppm per row of a known_states table, after the shift of its run; NaN where no m/z is expected."""
    pairs = list(zip(table["formula"], table["reference_adduct"]))
    expected = {pair: reference_mz(*pair) for pair in set(pairs)}
    theory = np.array([expected[pair] for pair in pairs])
    error = (table["precursor_mz"].to_numpy() - theory) / theory * 1e6
    for (_, name), rows in table.groupby(["unit_key", "instrument_class"]).indices.items():
        error[rows] -= run_shift(error[rows][~np.isnan(error[rows])], limits[name] / 2)
    return error


def read_limits(texts: list[str]) -> dict:
    """{"Orbitrap/FT": 5.0} from ["Orbitrap/FT=5"]."""
    limits = {name: float(value) for name, _, value in (text.rpartition("=") for text in texts)}
    if not all(name and value > 0 for name, value in limits.items()):
        raise ValueError("a mass limit reads <instrument class>=<ppm>")
    return limits


def testable(table, limits: dict) -> np.ndarray:
    """True where the reference lies within the limit of the instrument class. Every class of the table needs one."""
    missing = set(table["instrument_class"]) - set(limits)
    if missing:
        raise ValueError(f"no mass limit for {sorted(missing)}")
    limit = table["instrument_class"].map(limits).to_numpy(dtype=float)
    return np.abs(np.nan_to_num(mass_error(table, limits), nan=np.inf)) <= limit
