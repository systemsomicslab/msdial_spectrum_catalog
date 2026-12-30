"""Spectrum kernels: cleaning, the two similarities of the "same MS/MS" rule, modified cosine, searches over all pairs, grouping.

Same MS/MS (decided 2026-12-29 for the count of unique MS/MS): same polarity, precursor within 0.01 Da, spectral entropy similarity >= 0.5
(MS-DIAL's GetSpectralEntropySimilarity: frames of 0.05 Da) and enhanced reverse cosine >= 0.6 (Xing et al., Anal. Chem. 2025, 97, 17926;
fragments within 0.025 Da, penalty 0.6, the larger of the two directions)."""
from __future__ import annotations

import numpy as np

from jit import njit, prange

MAXP = 64          # peaks kept for the modified cosine
BW = 0.05          # width of an index bin, Da


@njit(parallel=True, cache=True)
def keep_mask(prec, off, mz, it, excl, rel):
    """Fragments below precursor - excl and >= rel of the strongest of them. Returns the mask, the number kept and that strongest intensity."""
    n = len(prec)
    keep = np.zeros(len(mz), np.bool_)
    cnt = np.zeros(n, np.int64)
    base = np.zeros(n, np.float32)
    for i in prange(n):
        b = 0.0
        for k in range(off[i], off[i + 1]):
            if mz[k] < prec[i] - excl and it[k] > b:
                b = it[k]
        base[i] = b
        if b <= 0:
            continue
        for k in range(off[i], off[i + 1]):
            if mz[k] < prec[i] - excl and it[k] >= rel * b:
                keep[k] = True
                cnt[i] += 1
    return keep, cnt, base


@njit(parallel=True, cache=True)
def entropy_frames(off, mz, it, width):
    """Entropy weighted intensities summed by frame, frames ascending: arrays (offset, frame, weight), total 1 per spectrum."""
    n = len(off) - 1
    frame = np.zeros(len(mz), np.int32)
    w = np.zeros(len(mz), np.float32)
    cnt = np.zeros(n, np.int64)
    for i in prange(n):
        a, b = off[i], off[i + 1]
        if b == a:
            continue
        s = 0.0
        for k in range(a, b):
            s += it[k]
        h = 0.0
        for k in range(a, b):
            p = it[k] / s
            if p > 0:
                h -= p * np.log2(p)
        e = 0.25 + 0.25 * h if h < 3 else 1.0
        t = 0.0
        c = -1
        for k in range(a, b):
            v = float(it[k]) ** e
            t += v
            f = int(mz[k] / width)
            if c >= 0 and frame[a + c] == f:
                w[a + c] += v
            else:
                c += 1
                frame[a + c] = f
                w[a + c] = v
        cnt[i] = c + 1
        for k in range(a, a + c + 1):
            w[k] /= t
    return cnt, frame, w


@njit(cache=True)
def entropy_similarity(fa, wa, na, fb, wb, nb):
    s = 0.0
    i = j = 0
    while i < na and j < nb:
        if fa[i] < fb[j]:
            i += 1
        elif fb[j] < fa[i]:
            j += 1
        else:
            x, y = wa[i], wb[j]
            z = x + y
            s += z * np.log2(z) - x * np.log2(x) - y * np.log2(y)
            i += 1
            j += 1
    return 0.5 * s


@njit(cache=True)
def reverse_cosine(qm, qi, rm, ri, tol, penalty):
    """Enhanced reverse cosine in both directions (a as query, b as query)."""
    na, nb = len(qm), len(rm)
    size = 512
    while True:          # profile spectra can have more candidate pairs than the first buffer holds
        I = np.empty(size, np.int32)
        J = np.empty(size, np.int32)
        P = np.empty(size, np.float64)
        c = 0
        j0 = 0
        last = -1
        simple = True
        for i in range(na):
            while j0 < nb and rm[j0] < qm[i] - tol:
                j0 += 1
            j = j0
            k = 0
            while j < nb and rm[j] <= qm[i] + tol:
                if c < size:
                    I[c], J[c], P[c] = i, j, float(qi[i]) * float(ri[j])
                c += 1
                if j <= last:
                    simple = False
                last = j
                k += 1
                j += 1
            if k > 1:
                simple = False
        if c <= size:
            break
        size = c
    sa = 0.0
    sb = 0.0
    for i in range(na):
        sa += qi[i]
    for j in range(nb):
        sb += ri[j]
    cov = ma = mb = 0.0
    if simple:
        for k in range(c):
            cov += np.sqrt(P[k])
            ma += qi[I[k]]
            mb += ri[J[k]]
    else:
        ua = np.zeros(na, np.bool_)
        ub = np.zeros(nb, np.bool_)
        for k in np.argsort(-P[:c], kind="mergesort"):
            if not ua[I[k]] and not ub[J[k]]:
                ua[I[k]] = True
                ub[J[k]] = True
                cov += np.sqrt(P[k])
                ma += qi[I[k]]
                mb += ri[J[k]]
    x = ma + (sa - ma) * (1 - penalty)
    y = mb + (sb - mb) * (1 - penalty)
    r1 = cov / np.sqrt(x * sb) if x > 0 and sb > 0 else 0.0
    r2 = cov / np.sqrt(y * sa) if y > 0 and sa > 0 else 0.0
    return min(1.0, r1), min(1.0, r2)


@njit(parallel=True, cache=True)
def same_pairs(prec, off, mz, it, foff, fcnt, frame, w, width, tol, penalty, xx, yy, nthr, cap):
    """All pairs i < j of spectra sorted by precursor, difference <= width, that satisfy the rule. One buffer per thread; edge counts show an overflow."""
    n = len(prec)
    edge = np.zeros(nthr, np.int64)
    EI = np.zeros((nthr, cap), np.int32)
    EJ = np.zeros((nthr, cap), np.int32)
    ES = np.zeros((nthr, cap), np.float32)
    for th in prange(nthr):
        for i in range(th, n, nthr):
            a = foff[i]
            j = i + 1
            while j < n and prec[j] - prec[i] <= width:
                b = foff[j]
                s = entropy_similarity(frame[a:], w[a:], fcnt[i], frame[b:], w[b:], fcnt[j])
                if s >= xx:
                    r1, r2 = reverse_cosine(mz[off[i]:off[i + 1]], it[off[i]:off[i + 1]], mz[off[j]:off[j + 1]], it[off[j]:off[j + 1]], tol, penalty)
                    if max(r1, r2) >= yy:
                        if edge[th] < cap:
                            q = edge[th]
                            EI[th, q], EJ[th, q], ES[th, q] = i, j, s
                        edge[th] += 1
                j += 1
    return edge, EI, EJ, ES


def flat(edge, *arrays):
    if (edge > arrays[0].shape[1]).any():
        raise SystemExit(f"edge buffer too small: {edge.max()} > {arrays[0].shape[1]}")
    out = [np.concatenate([x[h][: edge[h]] for h in range(len(edge))]) for x in arrays]
    o = np.lexsort((out[1], out[0]))          # order independent of the number of threads
    return [x[o] for x in out]


@njit(cache=True)
def _leader(order, ip, nb, sc):
    n = len(order)
    lead = np.zeros(n, np.bool_)
    cov = np.zeros(n, np.bool_)
    lab = np.full(n, -1, np.int64)
    for x in order:
        if cov[x]:
            continue
        lead[x] = True
        cov[x] = True
        for k in range(ip[x], ip[x + 1]):
            cov[nb[k]] = True
    for x in range(n):
        if lead[x]:
            lab[x] = x
            continue
        b = -1.0
        for k in range(ip[x], ip[x + 1]):
            if lead[nb[k]] and sc[k] > b:
                b = sc[k]
                lab[x] = nb[k]
    return lab


def csr(n, i, j, s):
    a, b, v = np.r_[i, j], np.r_[j, i], np.r_[s, s]
    o = np.lexsort((b, a))
    return np.searchsorted(a[o], np.arange(n + 1)), b[o], v[o]


def group(n, npk, i, j, s):
    """Representatives: spectra with most partners first (then most fragments, then lowest precursor); no two representatives satisfy the rule;
    every other spectrum joins its most similar representative. Returns the representative of each spectrum."""
    ip, nb, sc = csr(n, i, j, s)
    return _leader(np.lexsort((np.arange(n), -npk, -np.diff(ip))), ip, nb, sc)


@njit(parallel=True, cache=True)
def top_peaks(off, mz, it):
    """The MAXP strongest peaks of each cleaned spectrum, ascending m/z, square-root weights, unit length."""
    n = len(off) - 1
    M = np.zeros((n, MAXP), np.float32)
    W = np.zeros((n, MAXP), np.float32)
    N = np.zeros(n, np.int64)
    for i in prange(n):
        a, b = off[i], off[i + 1]
        c = b - a
        if c == 0:
            continue
        idx = np.arange(a, b)
        if c > MAXP:
            idx = np.sort(idx[np.argsort(-it[a:b], kind="mergesort")[:MAXP]])
        s = 0.0
        for q in range(len(idx)):
            M[i, q] = mz[idx[q]]
            W[i, q] = np.sqrt(it[idx[q]])
            s += it[idx[q]]
        s = np.sqrt(s)
        for q in range(len(idx)):
            W[i, q] /= s
        N[i] = len(idx)
    return M, W, N


@njit(cache=True)
def modified_cosine(pa, ma, wa, na, pb, mb, wb, nb, tol):
    """Modified cosine, greedy one to one. Returns score, matched peaks, matched without shift, score share of the shifted ones."""
    I = np.empty(256, np.int16)
    J = np.empty(256, np.int16)
    S = np.empty(256, np.float32)
    H = np.empty(256, np.int8)
    k = 0
    d = pa - pb
    for turn in range(2 if abs(d) > tol else 1):
        s = d if turn == 1 else 0.0
        j0 = 0
        for i in range(na):
            x = ma[i] - s
            while j0 < nb and mb[j0] < x - tol:
                j0 += 1
            j = j0
            while j < nb and mb[j] <= x + tol:
                if k < 256:
                    I[k], J[k], S[k], H[k] = i, j, wa[i] * wb[j], turn
                    k += 1
                j += 1
    if k == 0:
        return 0.0, 0, 0, 0.0
    ua = np.zeros(na, np.bool_)
    ub = np.zeros(nb, np.bool_)
    tot = sh = 0.0
    c = c0 = 0
    for q in np.argsort(-S[:k], kind="mergesort"):
        if not ua[I[q]] and not ub[J[q]]:
            ua[I[q]] = True
            ub[J[q]] = True
            tot += S[q]
            c += 1
            if H[q] == 0:
                c0 += 1
            else:
                sh += S[q]
    return tot, c, c0, sh


@njit(cache=True)
def postings(P, M, W, N, nb, loss):
    """Peaks (or neutral losses) by bin; P ascending, so spectrum numbers ascend within a bin."""
    cnt = np.zeros(nb + 2, np.int64)
    for i in range(len(P)):
        for k in range(N[i]):
            b = int((P[i] - M[i, k] if loss else M[i, k]) / BW)
            if 0 <= b < nb:
                cnt[b + 1] += 1
    st = np.cumsum(cnt)
    pos = st.copy()
    ids = np.empty(st[nb], np.int32)
    val = np.empty(st[nb], np.float32)
    wgt = np.empty(st[nb], np.float32)
    for i in range(len(P)):
        for k in range(N[i]):
            v = P[i] - M[i, k] if loss else M[i, k]
            b = int(v / BW)
            if 0 <= b < nb:
                q = pos[b]
                ids[q], val[q], wgt[q] = i, v, W[i, k]
                pos[b] += 1
    return st, ids, val, wgt


@njit(cache=True)
def _lower(a, lo, hi, x):
    while lo < hi:
        m = (lo + hi) >> 1
        if a[m] < x:
            lo = m + 1
        else:
            hi = m
    return lo


@njit(parallel=True, cache=True)
def lattice_pairs(first, last, P, M, W, N, F, L, win, allow, tol, t, minm, nthr, nb, cap):
    """Pairs i < j with i in first..last whose precursor difference is allowed (allow[int(1000 d)]), modified cosine >= t and >= minm matched peaks.
    The index gives an upper bound of the score; what passes is scored exactly."""
    n = len(P)
    st, ids, val, wgt = F
    st2, ids2, val2, wgt2 = L
    edge = np.zeros(nthr, np.int64)
    EI = np.zeros((nthr, cap), np.int32)
    EJ = np.zeros((nthr, cap), np.int32)
    ES = np.zeros((nthr, cap), np.float32)
    EC = np.zeros((nthr, cap), np.uint8)
    E0 = np.zeros((nthr, cap), np.uint8)
    EH = np.zeros((nthr, cap), np.float32)
    for th in prange(nthr):
        acc = np.zeros(n, np.float32)
        c = np.zeros(n, np.int16)
        touched = np.empty(n, np.int32)
        for i in range(first + th, last, nthr):
            pi = P[i]
            hi = np.searchsorted(P, pi + win, side="right")
            nt = 0
            for k in range(N[i]):
                for turn in range(2):
                    v = M[i, k] if turn == 0 else pi - M[i, k]
                    w = W[i, k]
                    A, D, V, Z = (st, ids, val, wgt) if turn == 0 else (st2, ids2, val2, wgt2)
                    for b in range(max(int((v - tol) / BW), 0), min(int((v + tol) / BW), nb - 1) + 1):
                        x = _lower(D, A[b], A[b + 1], i + 1)
                        e = A[b + 1]
                        while x < e:
                            j = D[x]
                            if j >= hi:
                                break
                            if abs(V[x] - v) <= tol:
                                dp = P[j] - pi
                                if allow[int(dp * 1000)] and not (turn == 1 and dp <= tol):
                                    if c[j] == 0:
                                        touched[nt] = j
                                        nt += 1
                                    acc[j] += w * Z[x]
                                    c[j] += 1
                            x += 1
            for x in range(nt):
                j = touched[x]
                if acc[j] >= t - 1e-4 and c[j] >= minm:
                    s, m, m0, sh = modified_cosine(pi, M[i], W[i], N[i], P[j], M[j], W[j], N[j], tol)
                    if s >= t and m >= minm:
                        if edge[th] < cap:
                            q = edge[th]
                            EI[th, q], EJ[th, q], ES[th, q], EC[th, q], E0[th, q], EH[th, q] = i, j, s, m, m0, sh / s
                        edge[th] += 1
                acc[j] = 0
                c[j] = 0
    return edge, EI, EJ, ES, EC, E0, EH


@njit(parallel=True, cache=True)
def best_reference(Q, P, M, W, N, F, L, tol, minm, nthr, nb, wmax, refs, top, keep):
    """For each spectrum in Q the `top` references (refs: mask over spectra) with the highest modified cosine, any precursor difference <= wmax."""
    n = len(P)
    st, ids, val, wgt = F
    st2, ids2, val2, wgt2 = L
    RJ = np.full((len(Q), top), -1, np.int64)
    RS = np.zeros((len(Q), top), np.float32)
    RC = np.zeros((len(Q), top), np.uint8)
    for th in prange(nthr):
        acc = np.zeros(n, np.float32)
        c = np.zeros(n, np.int16)
        touched = np.empty(n, np.int32)
        for qi in range(th, len(Q), nthr):
            i = Q[qi]
            pi = P[i]
            lo, hi = np.searchsorted(P, pi - wmax), np.searchsorted(P, pi + wmax, side="right")
            nt = 0
            for k in range(N[i]):
                for turn in range(2):
                    v = M[i, k] if turn == 0 else pi - M[i, k]
                    A, D, V, Z = (st, ids, val, wgt) if turn == 0 else (st2, ids2, val2, wgt2)
                    for b in range(max(int((v - tol) / BW), 0), min(int((v + tol) / BW), nb - 1) + 1):
                        for x in range(_lower(D, A[b], A[b + 1], lo), A[b + 1]):
                            j = D[x]
                            if j >= hi:
                                break
                            if refs[j] and j != i and abs(V[x] - v) <= tol and not (turn == 1 and abs(P[j] - pi) <= tol):
                                if c[j] == 0:
                                    touched[nt] = j
                                    nt += 1
                                acc[j] += W[i, k] * Z[x]
                                c[j] += 1
            for x in range(nt):
                j = touched[x]
                if acc[j] >= max(keep, RS[qi, top - 1]) and c[j] >= minm:
                    s, m, _, _ = modified_cosine(pi, M[i], W[i], N[i], P[j], M[j], W[j], N[j], tol)
                    if s >= keep and m >= minm and s > RS[qi, top - 1]:
                        y = top - 1
                        while y > 0 and RS[qi, y - 1] < s:
                            RS[qi, y], RJ[qi, y], RC[qi, y] = RS[qi, y - 1], RJ[qi, y - 1], RC[qi, y - 1]
                            y -= 1
                        RS[qi, y], RJ[qi, y], RC[qi, y] = s, j, m
                acc[j] = 0
                c[j] = 0
    return RJ, RS, RC
