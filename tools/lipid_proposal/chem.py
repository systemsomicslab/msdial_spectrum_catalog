"""Masses, ion forms, fatty chains and formula candidates.

Small functions and tables copied from tools/lipid_series/masses.py and series.py (branch feat/lipid-series, pull request 26), so that this folder stands
alone: ATOM, mass, read_adduct, FORMS, form_mass, FATTY_ACIDS, SPHINGOID, the chain ions, the small losses that most compounds show."""
from __future__ import annotations

import functools
import math
import re

import numpy as np

ATOM = {"H": 1.00782503207, "C": 12.0, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163, "S": 31.97207100, "F": 18.99840322, "Cl": 34.96885268,
        "Br": 78.9183371, "I": 126.904473, "Si": 27.9769265325, "Na": 22.9897692809, "K": 38.96370668, "Li": 7.01600455, "D": 2.0141017778}
ELECTRON = 0.00054857990946
C13 = 1.0033548378
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
_SPECIAL = {"ACN": "C2H3N", "FA": "CH2O2", "Hac": "C2H4O2", "HAc": "C2H4O2"}


def read_formula(text):
    """'C5H15NO4P' -> {'C': 5, ...}; None if it cannot be read."""
    f = (text or "").strip()
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", f):
        return None
    out = {}
    for element, count in _TOKEN.findall(f):
        if element not in ATOM:
            return None
        out[element] = out.get(element, 0) + (int(count) if count else 1)
    return out


def mass_of(counts):
    """Mass of element counts; negative counts are allowed (a difference of two formulas)."""
    return sum(ATOM[e] * n for e, n in counts.items())


def mass(text):
    c = read_formula(text)
    return None if c is None else mass_of(c)


def write_formula(counts):
    """Hill order: C, H, then the others by name."""
    order = [e for e in ("C", "H") if counts.get(e)] + sorted(e for e, n in counts.items() if n and e not in ("C", "H"))
    return "".join(e + (str(counts[e]) if counts[e] != 1 else "") for e in order)


CH2, H2, H2O, NH3, PROTON = mass("CH2"), mass("H2"), mass("H2O"), mass("NH3"), ATOM["H"] - ELECTRON


@functools.lru_cache(None)
def read_adduct(adduct):
    """(number of molecules, mass added to them, signed charge) of a text such as [M+HCOO]-; None if it cannot be read."""
    m = re.fullmatch(r"\[(\d*)M((?:[+-]\d*[A-Za-z][A-Za-z0-9]*)*)\](\d*)([+-])", adduct or "")
    if not m:
        return None
    added = 0.0
    for sign, count, group in re.findall(r"([+-])(\d*)([A-Za-z][A-Za-z0-9]*)", m[2]):
        v = mass(_SPECIAL.get(group, group))
        if v is None:
            return None
        added += (1 if sign == "+" else -1) * int(count or 1) * v
    charge = int(m[3] or 1) * (1 if m[4] == "+" else -1)
    return int(m[1] or 1), added - charge * ELECTRON, charge


# ---- ion forms of one molecule: what is added to M (charge 1)
FORMS = {
    1: ["H", "NH4", "Na", "K", "Li", "C2H4N", "C2H3NNa", "CH5O", "C3H9O", "C2H8N", "C4H12N", "C6H16N", "C2H7N2", "Na2-H", "NaK-H", "CHO2Na2", "C2H3O2Na2", "C2H2O4Na3", "CH2O2Na",
        "C2H4O2Na", "CHO2NaK", "e", "-HO", "-H3O2", "-H5O3", "-H2N", "-CHO", "-CHO2", "-C2H3O2", "-H4PO4"],
    -1: ["-H", "CHO2", "C2H3O2", "Cl", "Br", "I", "NO3", "HSO4", "H2PO4", "C2F3O2", "Na-H2", "K-H2", "CO2Na", "C2HO4Na2", "C3HO6Na3", "C2H2O2Na", "C2H2O4Na", "C4H5O4Na2", "C4H6O4Na",
         "C3H4O4Na", "C2H3O4", "C4H7O4", "CO2K", "HCO3", "e", "-H3O", "-H5O2", "-CHO2", "-CH3", "-H4N"],
}
MAIN = {1: ["H", "NH4", "Na", "K", "-HO"], -1: ["-H", "CHO2", "C2H3O2", "Cl"]}


def form_mass(text):
    if text == "e":
        return 0.0
    if text[0] == "-":
        return -mass(text[1:])
    plus, _, minus = text.partition("-")
    return mass(plus) - (mass(minus) if minus else 0.0)


def form_name(text, polarity):
    """'NH4' -> '[M+NH4]+'."""
    if text == "e":
        inner = ""
    elif text[0] == "-":
        inner = text
    else:
        inner = "+" + text
    return "[M%s]%s" % (inner, "+" if polarity > 0 else "-")


def on_lattice(d, tol, carbons=5, unsaturations=4):
    return min(abs(abs(d) - n * CH2 - m * H2) for n in range(carbons + 1) for m in range(-unsaturations, unsaturations + 1)) <= tol


@functools.lru_cache(None)
def form_differences(polarity, tol=0.004, same=0.0015):
    """Mass differences between two ion forms of one molecule, one of them common, without those that a homologue or a double bond would give too:
    ((difference, ((this form, partner form), ...)), ...). Forms with the same difference stand together: the mass alone cannot tell them apart."""
    rows = []
    for a in FORMS[polarity]:
        for b in FORMS[polarity]:
            d = form_mass(a) - form_mass(b)
            if a != b and (a in MAIN[polarity] or b in MAIN[polarity]) and abs(d) > 1.5 and not on_lattice(d, tol):
                rows.append((d, (form_name(a, polarity), form_name(b, polarity))))
    rows.sort()
    out = []
    for d, pair in rows:
        if out and d - out[-1][0] <= same:
            out[-1][1].append(pair)
        else:
            out.append([d, [pair]])
    return tuple((d, tuple(sorted(p))) for d, p in out)


# losses that most compounds show: no evidence of a head group
SMALL_LOSS = {k: mass(v) for k, v in {"H2O": "H2O", "2 H2O": "H4O2", "3 H2O": "H6O3", "NH3": "NH3", "NH3 + H2O": "NH5O", "NH3 + 2 H2O": "NH7O2", "CO": "CO", "CO2": "CO2", "HCOOH": "CH2O2",
                                      "CH3COOH": "C2H4O2", "H2O + CO2": "CH2O3", "CH3": "CH3", "CH4": "CH4", "C2H4": "C2H4", "CH3OH": "CH4O", "H2": "H2", "HCOONa": "CHO2Na", "CH3COONa": "C2H3O2Na"}.items()}

# ---- fatty acids C12-C26, 0-6 double bonds that are not implausibly close together
FATTY_ACIDS = [(n, m) for n in range(12, 27) for m in range(0, 7)
               if m == 0 or (n >= 14 and m == 1) or (m == 2 and n >= 16) or (m == 3 and n in (16, 18, 20, 22, 24))
               or (m == 4 and n in (18, 20, 22, 24)) or (m == 5 and n in (20, 22, 24)) or (m == 6 and n in (22, 24))]
FA = np.array([n * ATOM["C"] + (2 * n - 2 * m) * ATOM["H"] + 2 * ATOM["O"] for n, m in FATTY_ACIDS])
FA_NAME = ["%d:%d" % x for x in FATTY_ACIDS]
SPHINGOID = [(n, m) for n in range(16, 23) for m in range(0, 3)]
SPHINGOID_MZ = np.array([n * ATOM["C"] + (2 * n + 3 - 2 * m) * ATOM["H"] + ATOM["N"] + 2 * ATOM["O"] - 2 * H2O + PROTON for n, m in SPHINGOID])
SPHINGOID_NAME = ["%d:%d;O2" % x for x in SPHINGOID]
# (type, is it a loss, masses, names)
CHAIN_IONS = {1: [("acylium", False, FA - H2O + PROTON, FA_NAME), ("acyl glycerol", False, FA - H2O + PROTON + mass("C3H6O2"), FA_NAME), ("loss of fatty acid", True, FA, FA_NAME),
                  ("loss of ketene", True, FA - H2O, FA_NAME), ("loss of fatty acid + NH3", True, FA + NH3, FA_NAME), ("sphingoid base - 2 H2O", False, SPHINGOID_MZ, SPHINGOID_NAME)],
              -1: [("carboxylate", False, FA - PROTON, FA_NAME), ("loss of fatty acid", True, FA, FA_NAME), ("loss of ketene", True, FA - H2O, FA_NAME)]}
DISPLACED = (0.0120, -0.0120, 0.0200, -0.0200, 0.0280, -0.0280)          # Da; shifts that no other acid of C, H and O explains


# ---- formula candidates from a mass alone
def _grid(limits):
    e = [("N", limits["N"]), ("O", limits["O"]), ("P", limits["P"]), ("S", limits["S"]), ("Na", limits["Na"]), ("Cl", limits["Cl"])]
    g = np.stack(np.meshgrid(*[np.arange(n + 1) for _, n in e], indexing="ij"), -1).reshape(-1, len(e))
    return [x for x, _ in e], g, g @ np.array([ATOM[x] for x, _ in e])


@functools.lru_cache(None)
def _tables(kind, polarity):
    from .limits import ELEMENTS
    limits = dict(ELEMENTS)
    if kind == "ion" and polarity > 0:
        limits["Cl"] = 0
    return _grid(limits)


def formulas(value, tolerance, kind, polarity):
    """All formulas whose mass fits: [{formula, error_mda, dbe}], sorted by formula. kind 'ion': m/z of a singly charged ion, its formula with the charge;
    kind 'loss': mass of what is lost. The precursor is never asked."""
    from .limits import LEAST_DBE
    m = value + polarity * ELECTRON if kind == "ion" else value
    names, g, rest = _tables(kind, polarity)
    left = m - rest
    k = left > -tolerance
    g, left = g[k], left[k]
    c = np.arange(int(m // 12) + 1)
    h = np.rint((left[:, None] - 12 * c[None, :]) / ATOM["H"])
    error = left[:, None] - 12 * c[None, :] - h * ATOM["H"]          # measured minus calculated
    dbe = c[None, :] - (h + (g[:, names.index("Na")] + g[:, names.index("Cl")])[:, None]) / 2 + (g[:, names.index("N")] + g[:, names.index("P")])[:, None] / 2 + 1
    i, j = np.nonzero((h >= 0) & (np.abs(error) <= tolerance) & (dbe >= LEAST_DBE[kind]))
    out = []
    for a, b in zip(i, j):
        counts = {"C": int(c[b]), "H": int(h[a, b]), **{x: int(n) for x, n in zip(names, g[a])}}
        if any(counts.values()):
            out.append(dict(formula=write_formula(counts), error_mda=round(float(error[a, b]) * 1000, 2), dbe=float(dbe[a, b])))
    return sorted(out, key=lambda x: x["formula"])


def small_losses(loss, tolerance):
    return sorted(k for k, v in SMALL_LOSS.items() if abs(v - loss) <= tolerance)


assert abs(mass("C5H15NO4P") - ELECTRON - 184.07332) < 1e-4 and math.isclose(mass("H2O") + PROTON, 19.01784, abs_tol=1e-4)
