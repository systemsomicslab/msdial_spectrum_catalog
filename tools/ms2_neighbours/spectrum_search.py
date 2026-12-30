"""Cleaning of MS/MS spectra, modified cosine with its matched and rare peaks, and the search of all pairs.

Spectra are held as one array of m/z, one of intensity or weight, and the start of each spectrum (off). No precursor formula is used."""
from __future__ import annotations

import numpy as np
import pandas as pd

from neighbour_rule import LARGEST_DIFFERENCE, RARE, SAME_MASS, TOLERANCE
from numba_or_plain import njit, prange

FRAME = 0.05                   # Da, bins of the search index
BIN = 0.01                     # Da, bins of the table of rare fragments
SLACK = 1e-3                   # the index holds 32 bit numbers: search a little wider, the exact comparison decides


@njit(parallel=True, cache=True)
def clean(precursor, off, mz, intensity):
    """Peaks of at least 1 % of the base peak, up to the precursor, without 17 Da around it. Weight: square root, unit length."""
    n = len(precursor)
    count, keep = np.zeros(n + 1, np.int64), np.zeros(len(mz), np.uint8)
    for i in prange(n):
        p, base, c = precursor[i], 0.0, 0
        for k in range(off[i], off[i + 1]):
            base = max(base, float(intensity[k]))
        for k in range(off[i], off[i + 1]):
            z, w = float(mz[k]), float(intensity[k])
            if w > 0 and w >= 0.01 * base and z <= p + 0.025 and abs(z - p) > 17.0:
                keep[k] = 1
                c += 1
        count[i + 1] = c
    start = np.cumsum(count)
    out, weight = np.empty(start[n], np.float32), np.empty(start[n], np.float32)
    for i in prange(n):
        a, total = start[i], 0.0
        for k in range(off[i], off[i + 1]):
            if keep[k]:
                w = np.sqrt(intensity[k])
                out[a], weight[a] = mz[k], w
                total += w * w
                a += 1
        for k in range(start[i], a):
            weight[k] /= np.sqrt(total)
        order = np.argsort(out[start[i]:a], kind="mergesort")
        out[start[i]:a] = out[start[i]:a][order]
        weight[start[i]:a] = weight[start[i]:a][order]
    return start, out, weight


@njit(cache=True)
def _candidates(pa, ma, wa, pb, mb, wb, tol, I, J, S, H):
    """Pairs of peaks within the tolerance, in place and then shifted by the precursor difference. Arrays of length 0: count only."""
    n, d = 0, pa - pb
    for shifted in range(2 if abs(d) > tol else 1):
        move, first = (d if shifted else 0.0), 0
        for i in range(len(ma)):
            x = float(ma[i]) - move
            while first < len(mb) and float(mb[first]) < x - tol:
                first += 1
            j = first
            while j < len(mb) and float(mb[j]) <= x + tol:
                if len(I):
                    I[n], J[n], S[n], H[n] = i, j, float(wa[i]) * float(wb[j]), shifted
                n += 1
                j += 1
    return n


@njit(cache=True)
def compare(pa, ma, wa, pb, mb, wb, tol, fragment, loss, rare):
    """Modified cosine with greedy one-to-one matching -> (score, matched peaks, of them rare).

    A match in place is rare when the fragment is rare, a shifted match when the neutral loss is. Both are read from spectrum a."""
    none, no_score = np.empty(0, np.int64), np.empty(0, np.float64)
    n = _candidates(pa, ma, wa, pb, mb, wb, tol, none, none, no_score, none)
    if n == 0:
        return 0.0, 0, 0
    I, J, S, H = np.empty(n, np.int64), np.empty(n, np.int64), np.empty(n, np.float64), np.empty(n, np.int64)
    _candidates(pa, ma, wa, pb, mb, wb, tol, I, J, S, H)
    used_a, used_b = np.zeros(len(ma), np.uint8), np.zeros(len(mb), np.uint8)
    score, matched, rare_matched = 0.0, 0, 0
    for q in np.argsort(S, kind="mergesort")[::-1]:
        i, j = I[q], J[q]
        if used_a[i] == 0 and used_b[j] == 0:
            used_a[i] = used_b[j] = 1
            score += S[q]
            matched += 1
            rare_matched += share(loss, pa - float(ma[i])) < rare if H[q] else share(fragment, float(ma[i])) < rare
    return score, matched, rare_matched


@njit(cache=True)
def share(table, x):
    b = int(x / BIN)
    return float(table[b]) if 0 <= b < len(table) else 0.0


@njit(cache=True)
def index(precursor, off, mz, weight, frames, loss):
    """For every frame of fragment m/z (or neutral loss): spectrum, value and weight of its peaks, spectra ascending."""
    count = np.zeros(frames + 1, np.int64)
    for i in range(len(precursor)):
        for k in range(off[i], off[i + 1]):
            b = int((precursor[i] - float(mz[k]) if loss else float(mz[k])) / FRAME)
            if 0 <= b < frames:
                count[b + 1] += 1
    start = np.cumsum(count)
    at, n = start.copy(), start[frames]
    who, value, w = np.empty(n, np.int32), np.empty(n, np.float32), np.empty(n, np.float32)
    for i in range(len(precursor)):
        for k in range(off[i], off[i + 1]):
            v = precursor[i] - float(mz[k]) if loss else float(mz[k])
            b = int(v / FRAME)
            if 0 <= b < frames:
                q = at[b]
                who[q], value[q], w[q] = i, v, weight[k]
                at[b] += 1
    return start, who, value, w


@njit(cache=True)
def _first(a, lo, hi, x):
    while lo < hi:
        m = (lo + hi) >> 1
        if a[m] < x:
            lo = m + 1
        else:
            hi = m
    return lo


@njit(parallel=True, cache=True)
def _search(query, precursor, off, mz, weight, by_fragment, by_loss, fragment, loss, rare, cosine, min_matched, min_rare, widest, tol, threads, frames, room):
    """Each query against the heavier spectra. Pass 1 marks the spectra that share enough rare peaks (short lists). Pass 2 adds up an upper
    bound of the cosine for the marked ones. What is left is compared exactly, so no pair is lost."""
    n, found = len(precursor), np.zeros(threads, np.int64)
    A, B = np.zeros((threads, room), np.int32), np.zeros((threads, room), np.int32)
    S, M, R = np.zeros((threads, room), np.float32), np.zeros((threads, room), np.int16), np.zeros((threads, room), np.int16)
    for t in prange(threads):
        marks, bound, touched = np.zeros(n, np.uint8), np.zeros(n, np.float32), np.empty(n, np.int32)
        for q in range(t, len(query), threads):
            i = query[q]
            p, last, nt = precursor[i], np.searchsorted(precursor, precursor[i] + widest, side="right"), 0
            for stage in range(2):
                if stage == 1 and nt == 0:
                    break
                for x in range(off[i], off[i + 1]):
                    for shifted in range(2):
                        v = p - float(mz[x]) if shifted else float(mz[x])
                        if stage == 0 and share(loss if shifted else fragment, v) >= rare:
                            continue
                        start, who, value, w = by_loss if shifted else by_fragment
                        v32 = np.float32(v)
                        for b in range(max(int((v - tol - SLACK) / FRAME), 0), min(int((v + tol + SLACK) / FRAME), frames - 1) + 1):
                            y = _first(who, start[b], start[b + 1], i + 1)
                            while y < start[b + 1]:
                                j = who[y]
                                if j >= last:
                                    break
                                if abs(value[y] - v32) <= tol + SLACK:
                                    if stage == 1:
                                        if marks[j] >= min_rare:
                                            bound[j] += weight[x] * w[y]
                                    else:
                                        if marks[j] == 0:
                                            touched[nt] = j
                                            nt += 1
                                        if marks[j] < 255:
                                            marks[j] += 1
                                y += 1
            for x in range(nt):
                j = touched[x]
                if marks[j] >= min_rare and bound[j] >= cosine - 2e-3 and off[j + 1] - off[j] >= min_matched:
                    s, m, r = compare(p, mz[off[i]:off[i + 1]], weight[off[i]:off[i + 1]], precursor[j], mz[off[j]:off[j + 1]], weight[off[j]:off[j + 1]], tol, fragment, loss, rare)
                    if s >= cosine and m >= min_matched and r >= min_rare:
                        e = found[t]
                        if e < room:
                            A[t, e], B[t, e], S[t, e], M[t, e], R[t, e] = i, j, s, m, r
                        found[t] += 1
                marks[j], bound[j] = 0, 0
    return found, A, B, S, M, R


def neighbours(precursor, off, mz, intensity, fragment, loss, rule, threads=8, step=40_000, room=200_000, say=lambda *a: None):
    """All pairs of spectra that fit the rule. precursor must ascend; intensity: uncleaned peaks.

    fragment, loss: share of the spectra per bin (rare_fragments.py). -> table a, b (positions, b heavier), cosine, matched, rare_matched,
    difference, same_mass; and the number of peaks of each spectrum after cleaning."""
    precursor = np.asarray(precursor, float)
    if (np.diff(precursor) < 0).any():
        raise ValueError("the precursors must ascend")
    if rule.rare < 1:
        raise ValueError("the search starts from rare peaks: a rule needs at least one")
    columns = ["a", "b", "cosine", "matched", "rare_matched"]
    start, z, w = clean(precursor, np.asarray(off, np.int64), np.asarray(mz, np.float32), np.asarray(intensity, np.float32))
    peaks, parts = np.diff(start), [pd.DataFrame({c: np.empty(0, t) for c, t in zip(columns, (np.int32, np.int32, np.float32, np.int16, np.int16))})]
    if len(precursor):
        frames = int((precursor[-1] + 5) / FRAME) + 1
        by_fragment, by_loss = index(precursor, start, z, w, frames, False), index(precursor, start, z, w, frames, True)
        usable = np.flatnonzero(peaks >= rule.matched)
        for a in range(0, len(usable), step):
            while True:
                r = _search(usable[a:a + step], precursor, start, z, w, by_fragment, by_loss, fragment, loss, RARE, rule.cosine, rule.matched, rule.rare,
                            LARGEST_DIFFERENCE, TOLERANCE, threads, frames, room)
                if r[0].max() <= room:
                    break
                room = 2 * int(r[0].max())                      # more pairs than room: once more with enough of it
            parts.append(pd.DataFrame({c: np.concatenate([x[t][:r[0][t]] for t in range(threads)]) for c, x in zip(columns, r[1:])}))
            say("spectra", min(a + step, len(usable)), "of", len(usable), "pairs", sum(map(len, parts)))
    d = pd.concat(parts, ignore_index=True)
    d["difference"] = precursor[d.b.to_numpy()] - precursor[d.a.to_numpy()]
    d["same_mass"] = d.difference <= SAME_MASS
    return d.sort_values(["a", "b"]).reset_index(drop=True), peaks
