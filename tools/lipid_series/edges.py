"""Step 3. Pairs of nodes that could be neighbours in a homologous series, and what retention time says about them.

  edges.py --out FOLDER

Modified cosine >= 0.7 with >= 4 matched fragments (0.015 Da) between nodes of the same polarity, m/z >= 200, accurate-mass MS/MS, whose precursors
differ by n x CH2 + m x H2 (n = 1..4, m = -3..3) within 0.16 Da (the wide band gives the wrong spacings of the chance level from the same list),
by nothing (<= 0.012 Da) or by the repeat unit of a polymer. No name is used.

out: edges_pos.npz / edges_neg.npz
     i j       nodes, j the heavier one          d       precursor difference (run shifts removed)
     n m r     lattice point and residual (Da)   s c c0  score, matched fragments, of them without shift
     nc up dn  common runs that order chains; in how many of them j elutes later / earlier by > 0.02 min
     runs_order.tsv: which runs order chains (pairs of the same annotated class; reversed phase in the catalog where fewer than 20 pairs exist)"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kernels as K  # noqa: E402
from files import read_json  # noqa: E402
from jit import njit, prange  # noqa: E402
from masses import CH2, H2, mass  # noqa: E402

TOL, COS, MIN_MATCHED, MIN_MZ, BAND = 0.015, 0.7, 4, 200.0, 0.16
UNITS = {"PEG": "C2H4O", "PPG": "C3H6O", "PTHF": "C4H8O", "siloxane": "C2H6OSi", "CF2": "CF2", "C2F4": "C2F4", "C3F6O": "C3F6O", "nylon 6": "C6H11NO",
         "nylon 66": "C12H22N2O2", "PET": "C10H8O4", "PBT": "C12H12O4", "PMMA": "C5H8O2", "polycaprolactone": "C6H10O2", "polylactide": "C3H4O2", "sodium formate": "CHO2Na",
         "sodium acetate": "C2H3O2Na", "potassium formate": "CHO2K"}
UNIT_MASS = {k: mass(v) for k, v in UNITS.items()}
LATTICE = np.array([(n, m) for n in range(1, 5) for m in range(-3, 4)])
LATTICE = LATTICE[np.argsort(LATTICE[:, 0] * CH2 + LATTICE[:, 1] * H2)]
LATTICE_MASS = LATTICE[:, 0] * CH2 + LATTICE[:, 1] * H2


@njit(parallel=True, cache=True)
def common_runs(I, J, ptr, run, rt, orders, mind):
    n, up, dn = np.zeros(len(I), np.int16), np.zeros(len(I), np.int16), np.zeros(len(I), np.int16)
    for e in prange(len(I)):
        a, ae, b, be = ptr[I[e]], ptr[I[e] + 1], ptr[J[e]], ptr[J[e] + 1]
        while a < ae and b < be:
            if run[a] < run[b]:
                a += 1
            elif run[a] > run[b]:
                b += 1
            else:
                if orders[run[a]]:
                    n[e] += 1
                    d = rt[b] - rt[a]
                    up[e] += d > mind
                    dn[e] += d < -mind
                a += 1
                b += 1
    return n, up, dn


@njit(cache=True)
def order_votes(I, J, ptr, run, rt, nrun, mind):
    ok, bad = np.zeros(nrun, np.int64), np.zeros(nrun, np.int64)
    for e in range(len(I)):
        a, ae, b, be = ptr[I[e]], ptr[I[e] + 1], ptr[J[e]], ptr[J[e] + 1]
        while a < ae and b < be:
            if run[a] < run[b]:
                a += 1
            elif run[a] > run[b]:
                b += 1
            else:
                d = rt[b] - rt[a]
                ok[run[a]] += d > mind
                bad[run[a]] += d < -mind
                a += 1
                b += 1
    return ok, bad


def search(P, off, mz, it, threads, log=print, cos=COS):
    """All candidate pairs among spectra sorted by precursor."""
    M, W, N = K.top_peaks(off, mz, it)
    nb = int((P[-1] + 5) / K.BW) + 1
    F, L = K.postings(P, M, W, N, nb, False), K.postings(P, M, W, N, nb, True)
    win = 4 * CH2 + 3 * 2.0157 + 0.2
    top = max(win, max(UNIT_MASS.values()) + 0.1)
    allow = np.zeros(int(top * 1000) + 20, np.bool_)
    allow[:12] = True
    for v in LATTICE_MASS:
        allow[max(12, int((v - BAND) * 1000)):int((v + BAND) * 1000)] = True
    for v in UNIT_MASS.values():
        allow[int((v - 0.006) * 1000):int((v + 0.006) * 1000)] = True
    out, step, a = [], max(20_000, len(P) // 12), 0
    while a < len(P):
        b, cap = min(len(P), a + step), 400_000
        while True:
            r = K.lattice_pairs(a, b, P, M, W, N, F, L, top, allow, TOL, cos, MIN_MATCHED, threads, nb, cap)
            if r[0].max() <= cap:
                break
            cap = int(r[0].max()) + 1
        out.append(K.flat(*r))
        log("queries", b, "of", len(P), "pairs", sum(len(x[0]) for x in out))
        a = b
    return [np.concatenate(v) for v in zip(*out)]


def node_runs(node, run, rt, n):
    """CSR over the nodes: runs (ascending) and the median retention time in each."""
    g = pd.DataFrame(dict(node=node, run=run, rt=rt)).groupby(["node", "run"], sort=True).rt.median().reset_index()
    return np.searchsorted(g.node.to_numpy(), np.arange(n + 1)), g.run.to_numpy(np.int64), g.rt.to_numpy(float)


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--threads", type=int, default=16)
    a = q.parse_args()
    f = lambda x: os.path.join(a.out, x)  # noqa: E731
    t0 = time.time()

    def log(*x):
        print("[%5.0f s]" % (time.time() - t0), *x, flush=True)
    n = pd.read_parquet(f("nodes.parquet"))
    s = pd.read_parquet(f("spec.parquet"), columns=["run", "node", "rt", "mz"])
    runs, ctx = pd.read_parquet(f("runs2.parquet")), read_json(f("context.json"))
    z = np.load(f("node_peaks.npz"))
    off, mz, it = z["off"], z["mz"], z["it"]
    g = s[s.node >= 0]
    ptr, nrun, nrt = node_runs(g.node.to_numpy(), g.run.to_numpy(), g.rt.to_numpy(), len(n))
    np.savez(f("node_runs.npz"), ptr=ptr, run=nrun, rt=nrt)
    lead_mz, node_mz, found = s.mz.to_numpy()[n.lead.to_numpy()], n.mz.to_numpy(), {}
    for pol, p in (("pos", 1), ("neg", -1)):
        k = np.flatnonzero((n.ion.to_numpy() == p) & (node_mz >= MIN_MZ) & ~n.trap.to_numpy(bool))
        k = k[np.argsort(lead_mz[k], kind="stable")]
        c = np.diff(off)[k]
        o = np.r_[0, np.cumsum(c)].astype(np.int64)
        t = np.repeat(off[k] - o[:-1], c) + np.arange(o[-1])
        i, j, sc, m, m0, _ = search(lead_mz[k].copy(), o, mz[t], it[t], a.threads, log)
        i, j = k[i], k[j]
        d = node_mz[j] - node_mz[i]
        i, j, d = np.where(d < 0, j, i), np.where(d < 0, i, j), np.abs(d)
        x = np.clip(np.searchsorted(LATTICE_MASS, d), 1, len(LATTICE) - 1)
        x = np.where(np.abs(LATTICE_MASS[x - 1] - d) < np.abs(LATTICE_MASS[x] - d), x - 1, x)
        found[pol] = dict(i=i, j=j, d=d, n=LATTICE[x, 0], m=LATTICE[x, 1], r=d - LATTICE_MASS[x], s=sc, c=m, c0=m0)
        log(pol, "nodes", len(k), "pairs", len(i))
    # which runs order chains: pairs of the same annotated class that differ by CH2 only
    cl = n.rule_class.astype("category").cat.codes.to_numpy()
    none = (n.rule_class == "").to_numpy() | n.rule_class.str.startswith("named").to_numpy()
    ok, bad = np.zeros(len(runs), np.int64), np.zeros(len(runs), np.int64)
    for e in found.values():
        h = (np.abs(e["r"]) <= 0.004) & (e["m"] == 0) & (e["d"] > 10) & (cl[e["i"]] == cl[e["j"]]) & ~none[e["i"]]
        u, v = order_votes(e["i"][h], e["j"][h], ptr, nrun, nrt, len(runs), 0.02)
        ok += u
        bad += v
    runs["pairs"], runs["right"] = ok + bad, ok / np.maximum(1, ok + bad)
    runs["chromatography"] = [ctx[u]["chromatography"] for u in runs.unit_key]
    runs["orders"] = np.where(runs.pairs >= 20, runs.right >= 0.8, runs.chromatography == "Reversed phase") & (runs.dup_of < 0)
    runs[["run", "unit_key", "accession", "chromatography", "pairs", "right", "orders"]].to_csv(f("runs_order.tsv"), sep="\t", index=False)
    log("runs that order chains", int(runs.orders.sum()), "tested by annotated pairs", int((runs.pairs >= 20).sum()), runs[runs.pairs >= 20].groupby("chromatography").right.median().round(2).to_dict())
    for pol, e in found.items():
        nc, up, dn = common_runs(e["i"], e["j"], ptr, nrun, nrt, runs.orders.to_numpy(), 0.02)
        np.savez(f(f"edges_{pol}.npz"), **e, nc=nc, up=up, dn=dn)
        log(pol, "pairs", len(nc), "on the lattice (4 mDa)", int(((np.abs(e["r"]) <= 0.004) & (e["d"] > 10)).sum()), "with a common run that orders chains", int((nc > 0).sum()))


if __name__ == "__main__":
    main()
