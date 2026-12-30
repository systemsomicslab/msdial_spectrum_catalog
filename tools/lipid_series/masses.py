"""Masses, ion forms and the names of lipid classes. No value here was fitted: everything follows from atomic masses."""
from __future__ import annotations

import functools
import re

ATOM = {"H": 1.00782503207, "C": 12.0, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163, "S": 31.97207100,
        "F": 18.99840322, "Cl": 34.96885268, "Br": 78.9183371, "I": 126.904473, "Si": 27.9769265325, "Na": 22.9897692809,
        "K": 38.96370668, "B": 11.0093054, "Se": 79.9165213, "Li": 7.01600455, "D": 2.0141017778}
ELECTRON = 0.00054857990946
C13 = 1.0033548378
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")
SPECIAL = {"ACN": "C2H3N", "FA": "CH2O2", "Hac": "C2H4O2", "HAc": "C2H4O2"}


def mass(formula):
    """Monoisotopic mass of a plain formula; None if it cannot be read ([2H] is accepted as D)."""
    f = (formula or "").strip().replace("[2H]", "D").replace("[13C]", "")
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", f):
        return None
    total = 0.0
    for element, count in _TOKEN.findall(f):
        if element not in ATOM:
            return None
        total += ATOM[element] * (int(count) if count else 1)
    return total


CH2, H2, PROTON = mass("CH2"), mass("H2"), ATOM["H"] - ELECTRON
H2O, NH3 = mass("H2O"), mass("NH3")


@functools.lru_cache(None)
def read_adduct(adduct):
    """(number of molecules, mass added to them, signed charge) of a text such as [M+HCOO]-; None if it cannot be read."""
    m = re.fullmatch(r"\[(\d*)M((?:[+-]\d*[A-Za-z][A-Za-z0-9]*)*)\](\d*)([+-])", adduct or "")
    if not m:
        return None
    added = 0.0
    for sign, count, group in re.findall(r"([+-])(\d*)([A-Za-z][A-Za-z0-9]*)", m[2]):
        v = mass(SPECIAL.get(group, group))
        if v is None:
            return None
        added += (1 if sign == "+" else -1) * int(count or 1) * v
    charge = int(m[3] or 1) * (1 if m[4] == "+" else -1)
    return int(m[1] or 1), added - charge * ELECTRON, charge


@functools.lru_cache(None)
def ion_mz(formula, adduct):
    """m/z of a formula in an ion form; nan if either cannot be read."""
    v, a = mass(formula), read_adduct(adduct)
    return float("nan") if v is None or a is None else (a[0] * v + a[1]) / abs(a[2])


_TOF = ("LCMS-9030", "LCMS-9050", "LCMS 9030", "LCMS 9050", "6545", "6546", "6550", "6530", "6540", "XEVO G2", "XEVO G3",
        "XEVO-G2", "XEVO-G3", "SYNAPT", "IMPACT", "MAXIS", "COMPACT", "TRIPLETOF", "X500")
_ORBITRAP = ("ORBITRAP", "FT", "Q EXACTIVE", "Q-EXACTIVE", "QEXACTIVE", "EXPLORIS", "ASTRAL", "SOLARIX")


def instrument_class(text):
    u = (text or "").upper()
    if "TOF" in u or any(n in u for n in _TOF):
        return "TOF"
    return "Orbitrap" if any(n in u for n in _ORBITRAP) else "other"


def vendor(text):
    u = (text or "").upper()
    for name, words in (("Shimadzu", ("LCMS-90", "LCMS 90")), ("Thermo", ("THERMO", "EXACTIVE", "ORBITRAP", "LTQ", "EXPLORIS")),
                        ("SCIEX", ("SCIEX", "TRIPLETOF", "ZENOTOF", "X500")), ("Bruker", ("BRUKER", "IMPACT", "MAXIS")),
                        ("Waters", ("XEVO", "SYNAPT")), ("Agilent", ("AGILENT", "QTOF")), ("Waters", ("WATERS",)), ("Shimadzu", ("SHIMADZU",))):
        if any(w in u for w in words):
            return name
    return "other"


# ---- fatty acids C12-C26, 0-6 double bonds that are not implausibly close together
FATTY_ACIDS = [(n, m) for n in range(12, 27) for m in range(0, 7)
               if m == 0 or (n >= 14 and m == 1) or (m == 2 and n >= 16) or (m == 3 and n in (16, 18, 20, 22, 24))
               or (m == 4 and n in (18, 20, 22, 24)) or (m == 5 and n in (20, 22, 24)) or (m == 6 and n in (22, 24))]


def fatty_acid(n, m):
    return n * ATOM["C"] + (2 * n - 2 * m) * ATOM["H"] + 2 * ATOM["O"]


FA_MASS = [fatty_acid(n, m) for n, m in FATTY_ACIDS]
# sphingoid bases d16-d22 with 0-2 double bonds: ion after the loss of two molecules of water
SPHINGOID = [(n, m) for n in range(16, 23) for m in range(0, 3)]
SPHINGOID_MZ = [n * ATOM["C"] + (2 * n + 3 - 2 * m) * ATOM["H"] + ATOM["N"] + 2 * ATOM["O"] - 2 * H2O + PROTON for n, m in SPHINGOID]

# ---- ion forms of one molecule: what is added to M (charge 1). Protonation, metal and amine adducts, solvent adducts, salt
# clusters of the usual mobile phases, and the small neutral losses that happen in the source.
FORMS = {
    1: ["H", "NH4", "Na", "K", "Li", "C2H4N", "C2H3NNa", "CH5O", "C3H9O", "C2H8N", "C4H12N", "C6H16N", "C2H7N2", "Na2-H", "NaK-H",
        "CHO2Na2", "C2H3O2Na2", "C2H2O4Na3", "CH2O2Na", "C2H4O2Na", "CHO2NaK", "e", "-HO", "-H3O2", "-H5O3", "-H2N", "-CHO", "-CHO2", "-C2H3O2", "-H4PO4"],
    -1: ["-H", "CHO2", "C2H3O2", "Cl", "Br", "I", "NO3", "HSO4", "H2PO4", "C2F3O2", "Na-H2", "K-H2", "CO2Na", "C2HO4Na2", "C3HO6Na3",
         "C2H2O2Na", "C2H2O4Na", "C4H5O4Na2", "C4H6O4Na", "C3H4O4Na", "C2H3O4", "C4H7O4", "CO2K", "HCO3", "e", "-H3O", "-H5O2", "-CHO2", "-CH3", "-H4N"],
}


def form_mass(text):
    if text == "e":
        return 0.0
    if text[0] == "-":
        return -mass(text[1:])
    plus, _, minus = text.partition("-")
    return mass(plus) - (mass(minus) if minus else 0.0)


def on_lattice(d, tol, carbons=5, unsaturations=4):
    return min(abs(abs(d) - n * CH2 - m * H2) for n in range(carbons + 1) for m in range(-unsaturations, unsaturations + 1)) <= tol


def form_differences(polarity, tol=0.004):
    """Mass differences between two ion forms of one molecule, without those that a homologue or a double bond would give too."""
    out = {}
    for a in FORMS[polarity]:
        for b in FORMS[polarity]:
            d = round(form_mass(a) - form_mass(b), 5)
            if a != b and abs(d) > 1.5 and not on_lattice(d, tol):
                out.setdefault(d, f"{a} / {b}")
    return out


# neutral losses that are shared by most compounds: no evidence of a head group
TRIVIAL_LOSS = {k: mass(v) for k, v in {
    "H2O": "H2O", "2 H2O": "H4O2", "3 H2O": "H6O3", "NH3": "NH3", "NH3+H2O": "NH5O", "NH3+2 H2O": "NH7O2", "CO": "CO", "CO2": "CO2",
    "HCOOH": "CH2O2", "CH3COOH": "C2H4O2", "H2O+CO": "CH2O2", "H2O+CO2": "CH2O3", "CH3": "CH3", "CH4": "CH4", "C2H4": "C2H4", "CH3OH": "CH4O", "H2": "H2",
    "HCOONa": "CHO2Na", "CH3COONa": "C2H3O2Na", "Na for H": "NaH"}.items()}
TRIVIAL_LOSS["Na for H"] = ATOM["Na"] - ATOM["H"]
# loss of a whole salt: the ion is a salt cluster of a lighter ion
SALT_LOSS = {k: mass(v) for k, v in {
    "HCOONa": "CHO2Na", "2 HCOONa": "C2H2O4Na2", "3 HCOONa": "C3H3O6Na3", "CH3COONa": "C2H3O2Na", "2 CH3COONa": "C4H6O4Na2", "HCOONa+CH3COONa": "C3H4O4Na2",
    "HCOOK": "CHO2K", "NaCl": "NaCl", "NaNO3": "NaNO3", "2 NaNO3": "Na2N2O6", "NaHCO3": "NaHCO3", "CF3COONa": "C2F3O2Na"}.items()}

# ---- names of the lipid rules
_CHAIN = re.compile(r"(?:[OP]-|[dtm])?\d+:\d+")


@functools.lru_cache(None)
def lipid_class(name):
    """'PC 16:0_18:1' -> 'PC', 'PC O-34:1' -> 'PC O-', 'Cer 18:1;O2/16:0' -> 'Cer ;O2'. '' for a name without a chain."""
    n = name.split("|")[0].strip()
    if n.startswith("w/o"):
        n = n.split(":", 1)[-1].strip()
    m = _CHAIN.search(n)
    if not m:
        return ""
    c = n[:m.start()].strip(" (-")
    if m.group(0)[0] in "OP":
        c += " " + m.group(0)[:2]
    if re.match(r"(Hex\d*Cer|Cer|SM|SHexCer|GM|GD|GT|GQ|ASM|AHexCer|PE-Cer|PI-Cer|MIPC|CerP|SL|SPB|NAE)", c):
        o = re.search(r";O(\d*)", n[m.end():])
        c += (" ;O" + (o.group(1) or "1")) if o else ""
    return c


def species(name):
    return name.split("|")[0].strip()
