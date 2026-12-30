"""Tests of a single representative MS/MS inside its own run: does this spectrum belong to a singly charged, monoisotopic ion with the stored m/z?

Every limit follows from masses, natural isotope abundances or the width of a peak; none was fitted to a list of candidates.

fragment_fit   another ion is left in the isolation window while the stored precursor is not, and the neutral losses fit that other ion
isotope        a co-eluting lighter ion lies k x 1.00335 Da below (k = 1..4; or 1.9970 Da: 37Cl, 41K) and is strong enough to give this height
isotope_window an isotope of a co-eluting neighbour, not of the same m/z, is at least twice as strong inside the isolation window
isotope_twins  small fragments come as 13C twins far above the natural ratio, so an isotope was isolated
charge         charge >= 2 by the adduct, by a partner or peak half a unit away, or by fragments above the precursor
dimer          the ion is 2 M + ion form, its monomer ion is in the MS/MS and co-elutes; or its two halves both co-elute (equal or different molecules)
blank          height in the blanks >= 1/3 of the upper quartile of the samples (runs with blanks only)"""
from __future__ import annotations

import numpy as np

from jit import njit, prange
from masses import C13, ELECTRON, H2O, NH3, PROTON, form_mass
from neighbour import LOSS, _near

DRT = 0.05                  # min; ions of one compound share the peak top
C_SHARE = 0.0107 / 0.9893   # 13C / 12C
FLAGS = ["fragment_fit", "isotope", "isotope_window", "isotope_twins", "charge", "dimer", "blank"]
BLANK_LIMIT = 1 / 3
DIMER_FORMS = {1: [form_mass(x) - ELECTRON for x in ("H", "NH4", "Na", "K")], -1: [form_mass(x) + ELECTRON for x in ("-H", "CHO2", "C2H3O2", "Cl")]}
MONOMER_FORMS = {1: [form_mass(x) - ELECTRON for x in ("H", "NH4", "Na", "-HO")], -1: [form_mass(x) + ELECTRON for x in ("-H", "CHO2", "C2H3O2")]}
HALF = C13 / 2


@njit(cache=True)
def _ratio(H, a, b, order, m):
    """height b / height a, summed over the files in which b is highest."""
    x = y = 0.0
    for q in range(m):
        f = order[q]
        x += H[b, f]
        y += H[a, f]
    return x / y if y > 0 else np.inf


@njit(cache=True)
def expected(k, mz):
    """Highest natural ratio (M+k)/M of an ion of this mass: a pure CH2 chain, Poisson; 1.1 for H, N, O."""
    lam = 1.1 * C_SHARE * mz / 14.01565
    r = 1.0
    for i in range(1, k + 1):
        r *= lam / i
    return r


@njit(parallel=True, cache=True, error_model="numpy")
def scan(mz, rt, H, ref, order, row, off, pm, pi, ion, LP, LN, ppm, FX1, FY1, FX2, FY2, shift):
    """One row per spot: see COLUMNS. shift (Da) displaces the partners of the isotope, charge and dimer tests and gives their chance level."""
    n = len(mz)
    sm = mz[order]
    nf = H.shape[1]
    X = np.zeros((n, 14), np.float32)
    for b in prange(n):
        if row[b] < 0:
            continue
        r = X[b]
        x, y = off[row[b]], off[row[b] + 1]
        m, t = mz[b], rt[b]
        tol = min(0.005, max(0.002, m * ppm * 1e-6))
        top = 0.0
        for j in range(x, y):
            top = max(top, pi[j])
        fo = np.argsort(-H[b])
        nt = min(3, nf)
        # ---- MS/MS alone
        tp = max(0.010, 2e-5 * m)
        own = other = om = above = half = 0.0
        for j in range(x, y):
            e = pm[j] - m
            if abs(e) <= tp:
                own = max(own, pi[j])
            elif abs(e) <= 1.5:
                if min(abs(e - C13), abs(e + 1.00783)) > 0.015 and abs(e - HALF) > 0.01 and pi[j] > other:
                    other, om = pi[j], pm[j]
            if e > 3.0:
                above = max(above, pi[j])
            if abs(e - HALF) <= 0.006:
                half = max(half, pi[j])
        L = LP if ion[b] > 0 else LN
        so = sn = 0.0
        if other > 0:
            for j in range(x, y):
                if pi[j] >= 0.02 * top and pm[j] < min(m, om) - 14:
                    tl = max(0.004, pm[j] * 1.5 * ppm * 1e-6)
                    p, q = _near(L, m - pm[j]) <= tl, _near(L, om - pm[j]) <= tl
                    so += pi[j] * (p and not q)
                    sn += pi[j] * (q and not p)
        r[0], r[1], r[2], r[3], r[4] = own / top, other / top, om - m if other > 0 else 0.0, so / top, sn / top
        r[5], r[6] = above / top, (half / own if own > 0 else 0.0)
        tested = twins = 0
        for j in range(x, y):
            if 60 < pm[j] < 400 and pm[j] < m - 5 and pi[j] >= 0.1 * top:
                best = 0.0
                for q in range(j + 1, y):
                    d = pm[q] - pm[j] - C13
                    if d > 0.004:
                        break
                    if abs(d) <= 0.0015 + 4e-6 * pm[j]:
                        best = max(best, pi[q])
                tested += 1
                twins += best >= (3 * C_SHARE * pm[j] / 12 + 0.05) * pi[j]
        r[7] = twins if twins >= 2 and 2 * twins >= tested else 0
        # ---- partners at the same retention time
        for k in range(1, 5):
            v = m - k * C13 + shift
            for q in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
                a = order[q]
                if abs(rt[a] - t) <= DRT and _ratio(H, a, b, fo, nt) <= 3 * expected(k, m) and r[8] == 0:
                    r[8] = k
        v = m - 1.9970 + shift
        for q in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
            a = order[q]
            if abs(rt[a] - t) <= DRT and _ratio(H, a, b, fo, nt) <= 0.7 and r[8] == 0:
                r[8] = 5
        for q in range(np.searchsorted(sm, m - 4.6), np.searchsorted(sm, m - 0.5)):
            a = order[q]
            if abs(rt[a] - t) > DRT:
                continue
            k = int(np.floor((m - mz[a]) / C13 + 0.5))
            if 1 <= k <= 4 and abs(m - mz[a] - k * C13) <= 0.5 and abs(m - mz[a] - k * C13) > tol and _ratio(H, a, b, fo, nt) <= 0.5 * expected(k, m):
                r[9] = k
        for s in (-1.0, 1.0):
            v = m + s * HALF + shift
            for q in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
                a = order[q]
                if abs(rt[a] - t) <= DRT:
                    z = _ratio(H, a, b, fo, nt)
                    if (s < 0 and z <= 3 * expected(1, 2 * m)) or (s > 0 and 1 / max(z, 1e-9) <= 3 * expected(1, 2 * m)):
                        r[10] = 1
        if m > 300:
            FX, FY = (FX1, FY1) if ion[b] > 0 else (FX2, FY2)
            for fx in FX:
                for fy in FY:
                    v = (m - fx) / 2 + fy + shift
                    seen = False
                    for j in range(x, y):
                        if abs(pm[j] - v) <= tol + 0.001 and pi[j] >= 0.05 * top:
                            seen = True
                    if seen:
                        for q in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
                            a = order[q]
                            if abs(rt[a] - t) <= DRT and _ratio(H, a, b, fo, nt) <= 1:
                                r[11] = 1
            # two different halves: a strong fragment is a stronger co-eluting ion, and so is the rest of the molecule
            for j in range(x, y):
                if pi[j] < 0.2 * top or pm[j] < 150 or pm[j] > m - 150 or r[11] > 0:
                    continue
                f = False
                for q in range(np.searchsorted(sm, pm[j] - tol), np.searchsorted(sm, pm[j] + tol)):
                    a = order[q]
                    f |= abs(rt[a] - t) <= DRT and _ratio(H, a, b, fo, nt) <= 0.5
                if f:
                    for fy in FY:
                        v = m - pm[j] + fy + shift
                        for q in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
                            a = order[q]
                            if abs(rt[a] - t) <= DRT and _ratio(H, a, b, fo, nt) <= 0.5:
                                r[11] = 2
            # two different molecules: both are stronger co-eluting ions, and the strongest fragment of one is in this MS/MS
            if m > 900 and r[11] == 0:
                for q in range(np.searchsorted(sm, m / 2 - 300), np.searchsorted(sm, m / 2 + 300)):
                    a = order[q]
                    if row[a] < 0 or abs(rt[a] - t) > DRT or _ratio(H, a, b, fo, nt) > 1:
                        continue
                    z, zm = 0.0, 0.0
                    for j in range(off[row[a]], off[row[a] + 1]):
                        if 100 < pm[j] < mz[a] - 1.5 and pi[j] > z:
                            z, zm = pi[j], pm[j]
                    f = False
                    for j in range(x, y):
                        f |= abs(pm[j] - zm) <= tol + 0.002 and pi[j] >= 0.05 * top
                    if z == 0 or not f:
                        continue
                    for fx in FX:
                        for f1 in FY:          # both molecules in the same ion form
                            v = m - fx - (mz[a] - f1) + f1 + shift
                            for w in range(np.searchsorted(sm, v - tol), np.searchsorted(sm, v + tol)):
                                if abs(rt[order[w]] - t) <= DRT and _ratio(H, order[w], b, fo, nt) <= 1:
                                    r[11] = 3
    return X


COLUMNS = ["own", "other", "other_offset", "loss_own", "loss_other", "above", "half_ms2", "twins", "iso_k", "iso_window", "half_ms1", "dimer"]


def blank_ratio(H, kinds):
    """median of the blanks / upper quartile of the samples (pooled QC where a run has no samples); nan without blanks or without a signal."""
    s = np.flatnonzero(kinds == 0)
    s = s if len(s) else np.flatnonzero(kinds == 1)
    b = np.flatnonzero(kinds == 2)
    if not len(s) or not len(b):
        return np.full(len(H), np.nan, np.float32)
    x, y = np.median(H[:, b], axis=1), np.percentile(H[:, s], 75, axis=1)
    return np.where((y > 0) | (x > 0), x / np.maximum(y, 1e-9), np.nan).clip(0, 1e3).astype(np.float32)


def features(s, a, orbitrap, shift=0.0):
    """s: spots of one run, a: its arrays. Returns {column: array over the spots}."""
    n = s.npk.to_numpy()
    row = np.where(n > 0, np.cumsum(n > 0) - 1, -1)
    off = np.r_[0, np.cumsum(n[n > 0])].astype(np.int64)
    H = np.nan_to_num(a["heights"]).astype(np.float64)
    mz, rt = s.mz.to_numpy(float), np.nan_to_num(s.rt.to_numpy(float), nan=-99.0)
    # peaks ascending in m/z inside each spectrum
    pm, pi = a["pmz"].astype(np.float64), a["pit"].astype(np.float64)
    o = np.lexsort((pm, np.repeat(np.arange(len(off) - 1), np.diff(off))))
    X = scan(mz, rt, H, s.file.to_numpy(np.int64), np.argsort(mz, kind="stable"), row, off, pm[o], pi[o], s.ion.to_numpy(np.int64), LOSS[1], LOSS[-1], 4.0 if orbitrap else 7.0,
             np.array(DIMER_FORMS[1]), np.array(MONOMER_FORMS[1]), np.array(DIMER_FORMS[-1]), np.array(MONOMER_FORMS[-1]), shift)
    out = {c: X[:, i] for i, c in enumerate(COLUMNS)}
    out["blank_ratio"] = blank_ratio(H, a["kinds"])
    return out


def flags(f, adduct):
    """Feature columns -> {gate: bool array}; for `blank` nan-aware: False where not testable."""
    z = np.array([len(x) > 2 and x[-2:-1].isdigit() for x in adduct])          # [M+2H]2+
    two = np.array([x.startswith(("[2M", "[3M")) for x in adduct])
    return {
        "fragment_fit": (f["other"] >= 0.03) & (f["other"] >= 3 * f["own"]) & ((f["loss_other"] > f["loss_own"]) | ((f["other"] >= 0.2) & (f["loss_own"] < 0.05))),
        "isotope": f["iso_k"] > 0,
        "isotope_window": f["iso_window"] > 0,
        "isotope_twins": f["twins"] > 0,
        "charge": z | (f["above"] >= 0.05) | (f["half_ms2"] >= 0.1) | (f["half_ms1"] > 0),
        "dimer": two | (f["dimer"] > 0),
        "blank": np.nan_to_num(f["blank_ratio"], nan=0.0) >= BLANK_LIMIT,
    }


assert abs(H2O + PROTON - 19.01784) < 1e-4 and abs(NH3 + PROTON - 18.03383) < 1e-4
