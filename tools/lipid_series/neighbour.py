"""The mark 'this MS/MS belongs to a stronger ion close by' (rule of 2026-12-30, checked by a second reader), for runs that hold no released marks.

A spot is marked strong when an ion within 3.3 Da and 0.1 min that is much stronger explains its MS/MS: the precursor of that ion is seen
in the MS/MS and the spot's own is not, or the MS/MS is that of the neighbour, and the neighbour explains at least half of the ion current.
Neutral losses of the spot itself that are at least as strong as the neighbour's precursor protect it. Differences from the released marks:
the proven side-peak lines of a run are not used, so some data independent marks are missing."""
from __future__ import annotations

import numpy as np

from jit import njit, prange
from masses import ATOM

ISO = 1.00335
REACH = {"Shimadzu": (2.6, 1.05), "SCIEX": (0.8, 0.6), "Thermo": (0.6, 0.6), "Waters": (0.5, 0.5), "Bruker": (0.5, 0.5), "Agilent": (0.5, 0.5)}
_BASIC = [18.010565, 36.02113, 17.026549, 35.037114, 27.994915, 43.989829, 46.005479, 60.021129, 74.036779, 32.026215, 15.023475, 162.052824, 180.063388, 146.057909, 176.032088,
          79.966331, 97.976896, 79.956815, 59.073499, 183.066044, 141.019094, 43.042199, 185.008923, 87.032028, 277.0563, 172.013675, 189.040224, 30.010565, 42.010565, 44.026215,
          28.0313, 54.010565, 64.016, 57.021464, 129.042593, 75.032028, 203.079373, 221.089938]
_FA = [12 * c + ATOM["H"] * (2 * c - 2 * u) + 2 * ATOM["O"] for c, u in ((14, 0), (15, 0), (16, 0), (16, 1), (17, 0), (18, 0), (18, 1), (18, 2), (18, 3), (20, 0), (20, 3), (20, 4), (20, 5),
                                                                       (22, 4), (22, 5), (22, 6), (24, 0), (24, 1))]
LOSS = {1: np.array(sorted(set(_BASIC + _FA + [x + 17.026549 for x in _FA] + [x - 18.010565 for x in _FA]))), -1: np.array(sorted(set(_BASIC + _FA + [x - 18.010565 for x in _FA])))}


@njit(cache=True)
def rarity(off, mz, it):
    """Share of the run's MS/MS that hold a peak (>= 3 % of the base) within about 0.01 Da of each peak."""
    H = np.zeros(300002, np.int32)
    last = np.full(300002, -1, np.int64)
    n = len(off) - 1
    f = np.ones(len(mz), np.float32)
    for turn in range(2):
        for s in range(n):
            top = 0.0
            for j in range(off[s], off[s + 1]):
                top = max(top, it[j])
            for j in range(off[s], off[s + 1]):
                b = min(int(mz[j] * 100), 300000)
                if turn == 0:
                    if it[j] >= 0.03 * top and last[b] != s:
                        H[b] += 1
                        last[b] = s
                else:
                    f[j] = (H[b] + (H[b - 1] if b > 0 else 0) + H[b + 1]) / n
    return f


@njit(cache=True)
def _near(L, x):
    q = np.searchsorted(L, x)
    b = 9.0
    for w in (q - 1, q):
        if 0 <= w < len(L):
            b = min(b, abs(L[w] - x))
    return b


@njit(parallel=True, cache=True, error_model="numpy")
def pairs(mz, rt, H, ref, order, row, off, pm, pi, rare, ion, LP, LN, dmax, drt, cap):
    """Features of every pair (spot b with MS/MS, stronger ion a). Columns: ratio iso own2 lossB lossA wcos nm mr q expl."""
    n = len(mz)
    sm = mz[order]
    cnt = np.zeros(n, np.int64)
    A = np.full((n, cap), -1, np.int32)
    for b in prange(n):
        if row[b] < 0 or ref[b] < 0 or not H[b, ref[b]] > 0:
            continue
        k = 0
        for q in range(np.searchsorted(sm, mz[b] - dmax), np.searchsorted(sm, mz[b] + dmax)):
            a = order[q]
            if a != b and abs(rt[a] - rt[b]) <= drt and H[a, ref[b]] >= 2 * H[b, ref[b]] and k < cap:
                A[b, k] = a
                k += 1
        cnt[b] = k
    p = np.zeros(n + 1, np.int64)
    p[1:] = np.cumsum(cnt)
    X = np.zeros((p[n], 12), np.float64)
    for b in prange(n):
        if cnt[b] == 0:
            continue
        x, y = off[row[b]], off[row[b] + 1]
        mb = mz[b]
        L = LP if ion[b] > 0 else LN
        top = 0.0
        for j in range(x, y):
            top = max(top, pi[j])
        for k in range(cnt[b]):
            a = A[b, k]
            ma = mz[a]
            d = mb - ma
            tol = max(0.012, ma * 2e-5)
            r = X[p[b] + k]
            r[10], r[11] = a, b
            r[0] = H[b, ref[b]] / H[a, ref[b]]
            iso = own = lo = ln = 0.0
            qi = -1
            for j in range(x, y):
                e = abs(pm[j] - mb)
                best = 9.0
                bq = -1
                for q in range(3):
                    z = ma + ISO * q
                    if abs(z - mb) < (0.015 if q == 0 else 0.03):
                        continue
                    if abs(pm[j] - z) < best:
                        best, bq = abs(pm[j] - z), q
                if best <= tol and best < e:
                    if pi[j] > iso:
                        iso, qi = pi[j], bq
                elif e <= tol:
                    own = max(own, pi[j])
                if pi[j] >= 0.02 * top and pm[j] <= min(mb, ma) - 14:
                    tl = max(0.005, pm[j] * 8e-6)
                    bo = _near(L, mb - pm[j])
                    bn = min(_near(L, ma - pm[j]), _near(L, ma - pm[j] + ISO))
                    if bo <= tl and bn > 1.5 * tl:
                        lo = max(lo, pi[j])
                    if bn <= tl and bo > 1.5 * tl:
                        ln = max(ln, pi[j])
            if mb > 250 and abs(d) > 0.034:          # monomer of a dimer
                pr = 1.007276 * ion[b]
                di = dn = 0.0
                for j in range(x, y):
                    if abs(pm[j] - (mb + pr) / 2) <= 0.008:
                        di = max(di, pi[j])
                    if abs(pm[j] - (ma + pr) / 2) <= 0.008:
                        dn = max(dn, pi[j])
                if di > dn:
                    lo = max(lo, di)
            r[1], r[2], r[3], r[4], r[8] = iso / top, own / top, lo / top, ln / top, qi
            # similarity from fragments that are rare in the run, and the share of the spot's ion current that the neighbour explains
            c = e_ = 0
            tq = tq2 = 0.0
            lim = min(ma, mb) - 1.5
            if row[a] >= 0:
                c, e_ = off[row[a]], off[row[a] + 1]
                for i in range(c, e_):
                    tq2 = max(tq2, pi[i])
                    if pm[i] < lim:
                        tq = max(tq, pi[i])
            tb = 0.0
            for j in range(x, y):
                if pm[j] < lim:
                    tb = max(tb, pi[j])
            r[5] = np.nan
            if tb > 0 and tq > 0:
                XX = YY = ZZ = 0.0
                nm = mr = 0
                for j in range(x, y):
                    if pm[j] < lim and pi[j] >= 0.05 * tb:
                        best = 0.0
                        for i in range(c, e_):
                            if abs(pm[i] - pm[j]) <= 0.012 and pi[i] >= 0.01 * tq and pi[i] > best:
                                best = pi[i]
                        w = min(1.0, max(0.0, -np.log10(max(rare[j], 1e-6)) / 2))
                        XX += w * pi[j]
                        ZZ += w * np.sqrt(pi[j] * best)
                        if best > 0:
                            nm += 1
                            if rare[j] <= 0.02:
                                mr += 1
                for i in range(c, e_):
                    if pm[i] < lim and pi[i] >= 0.05 * tq:
                        YY += min(1.0, max(0.0, -np.log10(max(rare[i], 1e-6)) / 2)) * pi[i]
                if XX > 0 and YY > 0:
                    r[5] = ZZ / np.sqrt(XX * YY)
                r[6], r[7] = nm, mr
            T = E = 0.0
            for j in range(x, y):
                q_ = pm[j]
                if pi[j] < 0.01 * top or q_ > max(ma, mb) + 3.5:
                    continue
                T += pi[j]
                e = abs(q_ - mb)
                best = 9.0
                for q in range(3):
                    z = ma + ISO * q
                    if abs(z - mb) >= (0.015 if q == 0 else 0.03):
                        best = min(best, abs(q_ - z))
                if best <= tol and best < e:
                    E += pi[j]
                    continue
                if e <= tol or abs(q_ - mb - ISO) <= tol or abs(q_ - mb - 2.0067) <= tol:
                    continue
                hit = False
                for i in range(c, e_):
                    if pi[i] >= 0.01 * tq2 and (abs(pm[i] - q_) <= 0.012 or (d > 0.6 and abs(pm[i] + ISO - q_) <= 0.012) or (d > 1.6 and abs(pm[i] + 2.0067 - q_) <= 0.012)):
                        hit = True
                        break
                if hit:
                    E += pi[j]
                elif q_ < min(ma, mb) - 14:
                    tl = max(0.005, q_ * 8e-6)
                    if min(_near(L, ma - q_), _near(L, ma - q_ - ISO)) <= tl and _near(L, mb - q_) > 1.5 * tl:
                        E += pi[j]
            r[9] = E / T if T > 0 else 0.0
    return X


def strong(X, mz, rt, maker, dia):
    """True per pair that satisfies the rule."""
    ratio, iso, own2, lossB, lossA, wcos, nm, mr, q, expl = X[:, :10].T
    a, b = X[:, 10].astype(int), X[:, 11].astype(int)
    d, ma = mz[b] - mz[a], mz[a]
    f1 = ma * 0.0005
    f = np.minimum(np.where(q == 1, f1, np.where(q == 2, f1 ** 2 / 2 + 0.005, 1.0)), 1.0)
    reff, dq = ratio / f, d - ISO * np.maximum(q, 0)
    V = (iso >= 0.03) & (iso >= 5 * own2) & (dq >= -3.2) & (dq <= 1.3) & (np.abs(d) >= 0.015)
    S = (wcos >= 0.7) & (nm >= 3) & (mr >= 1)
    lo, hi = REACH.get(maker, (0.0, 0.0))
    inr, fr = np.zeros(len(X), bool), np.zeros(len(X))
    for k in (0, 1, 2):
        x = d - ISO * k
        w = (x >= -lo) & (x <= hi) & (np.abs(x) >= (0.015 if k == 0 else 0.0))
        s = np.ones(len(X)) if k == 0 else np.minimum(f1, 1) if k == 1 else np.minimum(f1 ** 2 / 2 + 0.005, 1)
        inr |= w
        fr = np.where(w, np.maximum(fr, s), fr)
    rin = ratio / np.maximum(fr, 1e-6)
    near = np.abs(rt[b] - rt[a]) <= 0.05
    fit = (expl >= 0.5) | ((expl >= 0.3) & (dq >= -lo) & (dq <= hi))
    st = (V & (reff <= 0.1) & fit & (near | S)) | (V & S & fit & (reff <= 0.2)) | (S & ~V & inr & (rin <= 0.1) & (expl >= 0.5) & near & (own2 < 0.03))
    st &= ~(np.abs(d) < np.maximum(0.015, 4e-5 * ma)) & (np.abs(d) <= 3.3)
    st &= ~((lossB >= 0.05) & (lossB >= iso) & (lossB > lossA))          # an own neutral loss at least as strong
    return st & V & S if dia else st


def marks(spots, arrays, maker, dia):
    """Set of alignment IDs with a strong mark. spots: table of one run, arrays: its MS/MS peaks and heights."""
    n = spots.npk.to_numpy()
    row = np.where(n > 0, np.cumsum(n > 0) - 1, -1)
    off = np.r_[0, np.cumsum(n[n > 0])].astype(np.int64)
    if not len(off) > 2:
        return set()
    pm, pi = arrays["pmz"].astype(np.float64), arrays["pit"].astype(np.float64)
    mz, rt = spots.mz.to_numpy(float), np.nan_to_num(spots.rt.to_numpy(float), nan=-99.0)
    H = np.nan_to_num(arrays["heights"]).astype(np.float64)
    X = pairs(mz, rt, H, spots.file.to_numpy(np.int64), np.argsort(mz, kind="stable"), row, off, pm, pi, rarity(off, pm, pi), spots.ion.to_numpy(np.int64), LOSS[1], LOSS[-1], 3.3, 0.1, 400)
    if not len(X):
        return set()
    k = strong(X, mz, rt, maker, dia)
    out = set()
    fits = spots.fit.astype(str).to_numpy()
    for x in X[k]:
        a, b = int(x[10]), int(x[11])
        if b in out:
            continue
        s = _share(b, a, mz, row, off, pm, pi)
        own = x[2] >= 0.03 or (x[3] >= 0.05 and x[3] > x[4])
        if not (s < 0.5 and (own or fits[b] == "yes")):
            out.add(b)
    return {int(spots.aid.iloc[b]) for b in out}


def _share(b, a, mz, row, off, pm, pi):
    """Share of the spot's fragment current that the neighbour can bring in amount: its own MS/MS scaled by the precursor (or the strongest shared fragment), times 3."""
    x, y = pm[off[row[b]]:off[row[b] + 1]], pi[off[row[b]]:off[row[b] + 1]]
    mb, ma, top = mz[b], mz[a], y.max()
    lim = min(ma, mb) - 1.5
    f = (x < lim) & (y >= 0.01 * top)
    if row[a] < 0 or (f & (y >= 0.03 * top)).sum() < 3 or y[f].max() < 0.05 * top:
        return np.nan
    c, z = pm[off[row[a]]:off[row[a] + 1]], pi[off[row[a]]:off[row[a] + 1]]
    tol, d = max(0.012, ma * 2e-5), mb - ma

    def pre(m, h):
        return sum(h[np.abs(m - ma - ISO * q) <= tol].max(initial=0) for q in (0, 1, 2) if abs(ma + ISO * q - mb) >= 0.015)

    c1, z1 = c[c < lim], z[c < lim]
    af, yf = x[f], y[f]
    m = np.zeros(len(af))
    if len(c1):
        for s in [0.0] + ([ISO] if d > 0.6 else []) + ([2 * ISO] if d > 1.6 else []):
            for k in range(len(af)):
                m[k] = max(m[k], z1[np.abs(c1 + s - af[k]) <= 0.012].max(initial=0))
    pa = pre(c, z)
    s1 = pre(x, y) / pa if pa >= 0.03 * z.max() else 0.0
    k = int(np.argmax(m))
    s2 = yf[k] / m[k] if m[k] > 0 else 0.0
    return float(np.minimum(yf, 3 * max(s1, s2) * m).sum() / yf.sum())
