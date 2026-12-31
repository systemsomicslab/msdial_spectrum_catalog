"""Homologous series among the nodes: graph -> components -> compositions, and the tests of a whole series.

A series is a set of nodes on one lattice  m0 + c x CH2 + u x H2  (>= 4 compositions, >= 2 carbon numbers), held together by similar MS/MS
(edges.py) between pairs whose longer or more saturated partner elutes later in the runs that order chains."""
from __future__ import annotations

import collections
import os

import numpy as np
import pandas as pd

from files import read_tsv
from jit import njit, prange
from masses import (CH2, ELECTRON, FA_MASS, FORMS, H2, H2O, NH3, PROTON, SPHINGOID_MZ, TRIVIAL_LOSS, form_mass, mass, read_adduct)

MIN_COMPOSITIONS, MIN_CARBONS = 4, 2
HALF_SHARE = 0.5                 # a series fails a test when at least half of its compositions fail
ORDER_SHARE = 0.8                # runs of known lipid classes order 80-100 % of their homologues
DRT = 0.05                       # min, co-elution inside one run
NODE_GATES = ["fragment_fit", "isotope", "isotope_window", "isotope_twins", "charge", "dimer"]
SERIES_GATES = ["blank", "contaminant", "polymer_unit", "peptide", "retention", "known_class", "known_non_lipid", "other_ion_form", "ion_of_named_class", "in_source", "unspecific", "lipid_evidence"]
PROFILE_R, PROFILE_FILES = 0.9, 8          # correlation of the log heights of two ions of one compound; files in which both must be present
DIFFERENCE_WIDTH = 0.004                   # Da, a constant mass difference: two mass errors of 2 mDa


def tolerance(mz, orbitrap):
    """Da: 3 ppm (Orbitrap) or 5 ppm (time of flight), the accuracy after the shift of the run is removed."""
    return mz * np.where(orbitrap, 3e-6, 5e-6)


def pair_tolerance(a, b):
    return np.clip(np.hypot(a, b), 0.002, 0.004)


# ------------------------------------------------------------------ graph
@njit(cache=True)
def _walk(n, ptr, nb, dc, du, order):
    """Components (label = lowest position in `order`) and offsets (c, u) to their first member."""
    lab, c, u = np.full(n, -1, np.int64), np.zeros(n, np.int64), np.zeros(n, np.int64)
    q = np.empty(n, np.int64)
    k = 0
    for s in order:
        if lab[s] >= 0:
            continue
        lab[s] = k
        q[0] = s
        a, b = 0, 1
        while a < b:
            x = q[a]
            a += 1
            for e in range(ptr[x], ptr[x + 1]):
                y = nb[e]
                if lab[y] < 0:
                    lab[y] = k
                    c[y], u[y] = c[x] + dc[e], u[x] + du[e]
                    q[b] = y
                    b += 1
        k += 1
    return lab, c, u


@njit(cache=True)
def rows_of_units(n, i, j, jd, id_):
    """Longest path through each node. i, j: pairs (lighter, heavier) by ascending lighter one; jd, id_: the same pairs by descending heavier one."""
    up, down = np.ones(n, np.int64), np.ones(n, np.int64)
    for k in range(len(i)):
        up[j[k]] = max(up[j[k]], up[i[k]] + 1)
    for k in range(len(jd)):
        down[id_[k]] = max(down[id_[k]], down[jd[k]] + 1)
    return up + down - 1


@njit(parallel=True, cache=True)
def ladder(off, mz, it, units, tol, share):
    """Per spectrum: the longest row of fragments (>= share of the base peak) that differ by one repeat unit."""
    out = np.ones(len(off) - 1, np.int64)
    for s in prange(len(off) - 1):
        a, b = off[s], off[s + 1]
        top = 0.0
        for k in range(a, b):
            top = max(top, it[k])
        for u in units:
            for k in range(a, b):
                if it[k] < share * top:
                    continue
                n, v = 1, mz[k]
                while True:
                    hit = -1
                    for x in range(a + np.searchsorted(mz[a:b], v + u - tol), b):
                        if mz[x] > v + u + tol:
                            break
                        if it[x] >= share * top:
                            hit = x
                    if hit < 0:
                        break
                    v = mz[hit]
                    n += 1
                out[s] = max(out[s], n)
    return out


def pick(E, tol, delta=0.0, strict=True):
    """Pairs with the spacing CH2 + delta. strict: a common run that orders chains is demanded and must agree more often than not.
    Pairs whose order cannot be predicted (more double bonds on a hardly longer chain) are left out."""
    e = (E["d"] > 10) & (np.abs(E["r"] - E["n"] * delta) <= tol) & ((E["m"] >= 0) | (E["n"] > -2 * E["m"]))
    return e & ((E["up"] > E["dn"]) if strict else (E["up"] >= E["dn"]))


def find(E, mz, ntol, active, delta=0.0, strict=True, min_compositions=MIN_COMPOSITIONS):
    """Series over the active nodes: table node, series, c, u (offset to the lightest member), res."""
    tol = pair_tolerance(ntol[E["i"]], ntol[E["j"]])
    both = active[E["i"]] & active[E["j"]]
    h = pick(E, tol, delta, strict) & both
    same = (E["d"] <= tol) & both
    core = np.zeros(len(mz), bool)
    core[E["i"][h]] = core[E["j"][h]] = True
    same &= core[E["i"]] | core[E["j"]]
    k = h | same
    I, J = E["i"][k], E["j"][k]
    dc, du = np.where(h, E["n"], 0)[k].astype(np.int64), np.where(h, E["m"], 0)[k].astype(np.int64)
    empty = pd.DataFrame(dict(node=np.zeros(0, int), series=0, c=0, u=0, res=0.0))
    if not len(I):
        return empty
    nd = np.unique(np.r_[I, J])
    a, b = np.searchsorted(nd, I), np.searchsorted(nd, J)
    s, t, x, y = np.r_[a, b], np.r_[b, a], np.r_[dc, -dc], np.r_[du, -du]
    o = np.lexsort((t, s))
    lab, c, u = _walk(len(nd), np.searchsorted(s[o], np.arange(len(nd) + 1)), t[o], x[o], y[o], np.argsort(mz[nd], kind="stable"))
    T = pd.DataFrame(dict(node=nd, comp=lab, c=c, u=u, mz=mz[nd], t=ntol[nd])).sort_values(["comp", "mz", "node"], kind="stable")
    first = T.groupby("comp").mz.transform("first")
    T["res"] = T.mz - first - T.c * (CH2 + delta) - T.u * H2
    n = T.groupby("comp").node.transform("size")
    T = T[n >= min_compositions].reset_index(drop=True)
    if not len(T):
        return empty
    # one component can hold several lattices: the densest window of the residual becomes a series, then the next one
    rs, sp, cc, tt = T.res.to_numpy(), (T.c * 1000 + T.u).to_numpy(), T.c.to_numpy(), T.t.to_numpy()
    col, sid = np.full(len(T), -1), 0
    for idx in np.split(np.arange(len(T)), np.flatnonzero(np.diff(T.comp.to_numpy())) + 1):
        width = 2 * float(np.clip(np.median(tt[idx]) * np.sqrt(2), 0.002, 0.004))
        left = idx[np.argsort(rs[idx], kind="stable")]
        while len(left) >= min_compositions:
            v = rs[left]
            e = np.searchsorted(v, v + width, side="right")
            k = int((e - np.arange(len(v))).argmax())
            w = left[k:e[k]]
            if len(w) < min_compositions:
                break
            if len(np.unique(sp[w])) >= min_compositions and len(np.unique(cc[w])) >= MIN_CARBONS:
                col[w] = sid
                sid += 1
            left = np.r_[left[:k], left[e[k]:]]
    T["series"] = col
    T = T[T.series >= 0].copy()
    if not len(T):
        return empty
    f = T.sort_values(["series", "mz"], kind="stable").groupby("series")
    T["c"] -= f.c.transform("first").reindex(T.index)
    T["u"] -= f.u.transform("first").reindex(T.index)
    return T[["node", "series", "c", "u", "res"]].sort_values(["series", "c", "u", "node"]).reset_index(drop=True)


# ------------------------------------------------------------------ evidence of fatty chains in single spectra
DECOYS = [0.0, 0.0120, -0.0120, 0.0200, -0.0200, 0.0280, -0.0280]   # shifts that no other CHO acid explains
FA = np.array(FA_MASS)
CHAIN_IONS = {1: [("acylium", 0, FA - H2O + PROTON), ("acyl glycerol", 0, FA - H2O + PROTON + mass("C3H6O2")), ("loss of FA", 1, FA), ("loss of ketene", 1, FA - H2O),
                  ("loss of FA + NH3", 1, FA + NH3), ("sphingoid base", 0, np.array(SPHINGOID_MZ))],
              -1: [("carboxylate", 0, FA - PROTON), ("loss of FA", 1, FA), ("loss of ketene", 1, FA - H2O)]}


@njit(parallel=True, cache=True)
def _hits(rows, prec, off, mz, it, f, ppm, targets, loss, decoy):
    """Strongest relative intensity of any target per spectrum."""
    out = np.zeros(len(rows), np.float32)
    for q in prange(len(rows)):
        r = rows[q]
        a, b = off[r], off[r + 1]
        if b == a:
            continue
        top = 0.0
        for k in range(a, b):
            top = max(top, it[k])
        p = prec[r] * f[q]
        for t in targets:
            m = t + decoy
            if loss:
                v, tol = p - m, max(p * ppm[q] * 1e-6, 0.0015)
            else:
                v, tol = m, max(m * ppm[q] * 1e-6, 0.0010)
            if v < 60 or v > p - 1.5:
                continue
            i = a + np.searchsorted(mz[a:b], (v - tol) / f[q])
            while i < b and mz[i] * f[q] <= v + tol:
                out[q] = max(out[q], it[i] / top)
                i += 1
    return out


# immonium and first C-terminal ions of the amino acids (P, V, K/Q, hydroxy-P, I/L, Q, E, H, F, K, Y, K-y1, W, R-y1): residue - CO + H+, or residue + H2O + H+
PEPTIDE_IONS = [mass(x) - ELECTRON for x in ("C4H8N", "C4H10N", "C5H10N", "C4H8NO", "C5H12N", "C4H9N2O", "C4H8NO2", "C5H8N3", "C8H10N", "C5H13N2O", "C8H10NO", "C6H15N2O2", "C10H11N2", "C6H15N4O2")]


def peptide_ions(ion, prec, off, mz, it, shift, orbitrap):
    """Number of different amino acid ions (>= 5 % of the base peak), positive spectra only."""
    q = np.flatnonzero(ion == 1)
    f, ppm = 1 / (1 + shift[q] * 1e-6), np.where(orbitrap[q], 5.0, 10.0)
    out = np.zeros(len(ion), np.int64)
    for m in PEPTIDE_IONS:
        out[q] += _hits(q, prec, off, mz.astype(np.float64), it, f, ppm, np.array([m]), False, 0.0) >= 0.05
    return out


def chain_hits(ion, prec, off, mz, it, shift, orbitrap):
    """hit[decoy, node, type]: relative intensity of the strongest chain ion; decoy 0 = true masses."""
    H = np.zeros((len(DECOYS), len(ion), 6), np.float32)
    for p in (1, -1):
        q = np.flatnonzero(ion == p)
        f, ppm = 1 / (1 + shift[q] * 1e-6), np.where(orbitrap[q], 5.0, 10.0)
        for x, d in enumerate(DECOYS):
            for t, (_, loss, m) in enumerate(CHAIN_IONS[p]):
                H[x, q, t] = _hits(q, prec, off, mz.astype(np.float64), it, f, ppm, m, bool(loss), d)
    return H


# ------------------------------------------------------------------ co-elution
@njit(cache=True)
def _coeluting(run, rt, ptr, art, drt, cap):
    A, B = np.empty(cap, np.int64), np.empty(cap, np.int64)
    k = 0
    for q in range(len(run)):
        a, b = ptr[run[q]], ptr[run[q] + 1]
        x = a + np.searchsorted(art[a:b], rt[q] - drt)
        while x < b and art[x] <= rt[q] + drt:
            if k < cap:
                A[k], B[k] = q, x
            k += 1
            x += 1
    return k, A[:min(k, cap)], B[:min(k, cap)]


def coeluting(run, rt, ptr, art, drt=DRT):
    """Pairs (query, position in the table that is sorted by run and retention time)."""
    cap = 200_000
    while True:
        k, a, b = _coeluting(run, rt, ptr, art, drt, cap)
        if k <= cap:
            return a, b
        cap = k


@njit(parallel=True, cache=True)
def profile_r(a, b, ptr, h, least=PROFILE_FILES):
    """Correlation of the log heights of the spots a and b over the files that hold both; nan with fewer than `least` files or without any variation."""
    out = np.full(len(a), np.nan)
    for q in prange(len(a)):
        x, y = ptr[a[q]], ptr[b[q]]
        n, su, sv, uu, vv, uv = 0, 0.0, 0.0, 0.0, 0.0, 0.0
        for k in range(ptr[a[q] + 1] - x):
            u, v = float(h[x + k]), float(h[y + k])
            if u == u and v == v:
                n += 1
                su += u
                sv += v
                uu += u * u
                vv += v * v
                uv += u * v
        if n >= least:
            uu, vv, uv = uu - su * su / n, vv - sv * sv / n, uv - su * sv / n
            if uu > 1e-6 and vv > 1e-6:
                out[q] = uv / np.sqrt(uu * vv)
    return out


@njit(cache=True)
def constant_difference(group, d, comp, width):
    """Rows sorted by group and difference. Per group (0, 1, ...): the most different compositions inside a window of `width`, and that window [first, end)."""
    n = group[-1] + 1 if len(group) else 0
    best, first, end = np.zeros(n, np.int64), np.zeros(n, np.int64), np.zeros(n, np.int64)
    count = np.zeros(comp.max() + 1 if len(comp) else 0, np.int64)
    e = k = 0
    for i in range(len(d)):
        g = group[i]          # when a group ends its window is empty: e = i and k = 0
        while e < len(d) and group[e] == g and d[e] <= d[i] + width:
            k += count[comp[e]] == 0
            count[comp[e]] += 1
            e += 1
        if k > best[g]:
            best[g], first[g], end[g] = k, i, e
        count[comp[i]] -= 1
        k -= count[comp[i]] == 0
    return best, first, end


def one_difference(group, d, comp):
    """The most compositions with one mass difference per group. Table group -> n, d (median), rows of the window (positions in the input)."""
    if not len(d):
        return pd.DataFrame(dict(n=np.zeros(0, int), d=np.zeros(0))), []
    ids, g = np.unique(group, return_inverse=True)
    o = np.lexsort((d, g))
    n, a, b = constant_difference(g[o].astype(np.int64), d[o], np.unique(comp, return_inverse=True)[1][o].astype(np.int64), DIFFERENCE_WIDTH)
    rows = [o[x:y] for x, y in zip(a, b)]
    return pd.DataFrame(dict(n=n, d=[float(np.median(d[r])) for r in rows]), index=ids), rows


@njit(cache=True)
def _in_spectrum(node, m, f, off, mz, it, tol, share):
    """True where the spectrum of `node` holds m (theoretical scale; f = its run's factor) with >= share of its base peak."""
    out = np.zeros(len(node), np.bool_)
    for q in range(len(node)):
        x = node[q]
        if x < 0:
            continue
        a, b = off[x], off[x + 1]
        top = 0.0
        for k in range(a, b):
            top = max(top, it[k])
        i = a + np.searchsorted(mz[a:b], m[q] * f[q] - tol)
        while i < b and mz[i] <= m[q] * f[q] + tol:
            if it[i] >= share * top:
                out[q] = True
            i += 1
    return out


def constant(values, sp, inten, need, tol=0.005):
    """m/z values that occur in >= need species: (mean, species, median relative intensity)."""
    if not len(values):
        return []
    o = np.argsort(values, kind="stable")
    v, s, w = values[o], sp[o], inten[o]
    cut = np.flatnonzero(np.diff(v) > tol) + 1
    out = []
    for a, b in zip(np.r_[0, cut], np.r_[cut, len(v)]):
        k = len(np.unique(s[a:b]))
        if k >= need and v[b - 1] - v[a] <= 3 * tol:
            out.append((float(np.average(v[a:b], weights=w[a:b])), k, float(np.median(w[a:b]))))
    return out


# ------------------------------------------------------------------ contaminants
def read_contaminants(path=None):
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "contaminants.tsv")
    out = []
    for r in read_tsv(path):
        rest = (mass(r["rest"]) if r["rest"] else 0.0) + int(r["h"]) * mass("H")
        unit = mass(r["unit"]) if r["unit"] else 0.0
        members = np.array([(rest + n * CH2 - u * H2 + k * unit, n, u, k) for n in range(int(r["nmin"]), int(r["nmax"]) + 1) for u in range(int(r["umax"]) + 1) for k in range(int(r["kmin"]), int(r["kmax"]) + 1)])
        for p, forms, ev in ((1, r["pos"], r["evidence_pos"]), (-1, r["neg"], r["evidence_neg"])):
            for f in filter(None, forms.split(",")):
                mzs = members[:, 0] + form_mass(f) - p * ELECTRON
                o = np.argsort(mzs, kind="stable")
                out.append(dict(name=r["class"], polarity=p, form=f, mz=mzs[o], what=members[o, 1:].astype(int), unit=unit, evidence=[x for x in ev.split(",") if x], source=r["source"]))
    return out


ALKENE = np.array([n * CH2 for n in range(8, 23)])


def evidence_hit(e, polarity, prec, mz, rel, tol):
    """Is the fragment or neutral loss `e` of the table in this spectrum (>= 2 % of the base peak)?"""
    kind, _, what = e.partition(":")
    v = {"alkene": ALKENE, "amide": FA - H2O + NH3}.get(what) if kind == "l" else {"acyloxyethyl": FA - mass("H") + mass("C2H4") - ELECTRON}.get(what)
    if v is None:
        v = np.array([mass(what) - (polarity * ELECTRON if kind == "i" else 0.0)])
    v = prec - v if kind == "l" else v
    k = rel >= 0.02
    return bool(len(mz[k]) and (np.abs(mz[k][None, :] - v[:, None]) <= tol).any())


def lipid_rmd(mz):
    """Relative mass defect (ppm) with the nominal mass that is right for lipids below about m/z 1000."""
    return (mz - np.rint(mz * (1 - 0.0007))) / mz * 1e6
