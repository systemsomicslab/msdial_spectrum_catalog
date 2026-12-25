"""One collision-energy (CE) condition per tag: chosen on one half of the known compounds, tested on the other half.

A fragment is telling only at some energies, so a tag is not right or wrong as such. The condition is "CE >= X",
"CE <= X" or "any CE". On half A the condition with the most right tags is taken among those where more than `min_right` of the
tagged spectra are right; then half B says whether it holds. Both halves need `min_known` tagged spectra of
`min_compounds` compounds. The halves are made of compounds, never of spectra of one compound.

One split is one draw, so the same choice and test are repeated on SPLITS random splits: the condition must pass in at
least `min_splits` of them, or it is `unstable`.
CE is the value MS-DIAL stores for the scan, without its sign: normalized energy on Orbitrap/FT, eV on TOF instruments.
"""

from __future__ import annotations

import zlib

import numpy as np

BELOW = (20, 25, 30, 35, 40, 45)
ABOVE = (20, 25, 30, 35, 40, 45, 50)
CONDITIONS = [("any", 0.0, np.inf)] + [(f"<= {x}", 0.0, float(x)) for x in BELOW] \
    + [(f">= {x}", float(x), np.inf) for x in ABOVE]
SPLITS = 20


def halves(names: np.ndarray) -> np.ndarray:
    """0 or 1 per spectrum, from the compound's name."""
    unique, index = np.unique(names.astype(str), return_inverse=True)
    return np.array([zlib.crc32(name.encode()) % 2 for name in unique])[index]


def _enough(mask, compound, grade) -> bool:
    return mask.sum() >= grade["min_known"] and len(np.unique(compound[mask])) >= grade["min_compounds"]


def choose(right, ce, compound, part, grade):
    """The condition with the most right tags among those above the line in `part`, or None. Tagged spectra only."""
    best, most = None, -1
    for name, low, high in CONDITIONS:
        mask = part & (ce >= low) & (ce <= high)
        if _enough(mask, compound, grade) and right[mask].mean() > grade["min_right"] and right[mask].sum() > most:
            best, most = (name, low, high), right[mask].sum()
    return best


def test(right, ce, compound, half, grade):
    """(condition or None, result): `yes`, `no` or `few`."""
    found = choose(right, ce, compound, half == 0, grade)
    if found is None:
        return None, "no" if _enough((half == 0) & (ce >= 0), compound, grade) else "few"
    mask = (half == 1) & (ce >= found[1]) & (ce <= found[2])
    if not _enough(mask, compound, grade):
        return found, "few"
    return found, "yes" if right[mask].mean() > grade["min_right"] else "no"


def condition(right, ce, compound, names, grade, share) -> dict:
    """The CE columns of a row of rates, from its tagged spectra. right: bool; ce: NaN where not known."""
    ce = np.where(np.isnan(ce), -1.0, ce)
    half = halves(names)
    found, result = test(right, ce, compound, half, grade)
    row = {"with_ce_n": int((ce >= 0).sum()), "ce_result": result}
    if found is None:
        return row
    name, low, high = found
    unique, code = np.unique(compound, return_inverse=True)
    passed = [test(right, ce, compound, np.random.default_rng(i).integers(0, 2, len(unique))[code], grade)[1] == "yes"
              for i in range(SPLITS)]
    row.update(ce_condition=name, ce_min=low, ce_max="" if high == np.inf else high, ce_splits=float(np.mean(passed)))
    if result == "yes" and row["ce_splits"] < grade["min_splits"]:
        row["ce_result"] = "unstable"
    mask = (half == 1) & (ce >= low) & (ce <= high)
    if mask.any():
        found = share((~right[mask]).astype(float), compound[mask])
        row.update(test_wrong=found[""], test_wrong_lo=found["_lo"], test_wrong_hi=found["_hi"], test_n=found["_n"],
                   test_compounds=found["_compound_n"], test_ce_low=ce[mask].min(), test_ce_high=ce[mask].max())
    return row
