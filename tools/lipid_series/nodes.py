"""Step 2. The node table: one row per distinct representative MS/MS of all runs.

  nodes.py --out FOLDER [--marks marks.tsv --marked-runs runs.tsv] [--workers 8] [--only UNIT_KEYS.json]

1. Every representative MS/MS is tested in its own run (spotgates.py). MS/MS of a stronger ion close by (strong mark) are left out: the released marks
   where the run was tested for the release, the same rule computed here (neighbour.py) for other runs.
2. Cleaning: fragments below precursor - 1.5 Da and >= 1 % of the strongest of them; spectra with fewer than 3 fragments form no node.
3. Grouping with the rule for "the same MS/MS" (kernels.py), data dependent and data independent spectra apart.
4. m/z of a node: median of its spectra after the mass shift of each run was taken out.

out: spec.parquet (one row per representative MS/MS: run, alignment ID, node, flags, name), nodes.parquet, node_peaks.npz (spectrum of the representative),
     node_raw.npz (its uncleaned peaks), spots.npz (all alignment spots). Run and row order are fixed, so the same input gives the same tables."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kernels as K  # noqa: E402
import neighbour  # noqa: E402
import spotgates  # noqa: E402
from files import read_json, read_tsv, write_json  # noqa: E402
from jit import njit  # noqa: E402
from masses import lipid_class, species, vendor  # noqa: E402

EXCL, REL, MIN_PEAKS = 1.5, 0.01, 3
WIDTH, TOL, PENALTY, XX, YY = 0.01, 0.025, 0.6, 0.5, 0.6
TRAP_CAPABLE = "LTQ|Velos|Fusion|ID-X|IQ-X|Lumos|Tribrid"
HPLC_ONLY = "Agilent 1100 HPLC|Agilent 1200 HPLC"
T0 = time.time()


def log(*a):
    print("[%5.0f s]" % (time.time() - T0), *a, flush=True)


@njit(cache=True)
def _loss_hist(prec, off, mz, it):
    A = np.zeros(3, np.int64)
    for i in range(len(prec)):
        top = 0.0
        for k in range(off[i], off[i + 1]):
            top = max(top, it[k])
        for k in range(off[i], off[i + 1]):
            if it[k] >= 0.1 * top:
                for x in (17.02655, 18.01056, 36.02113, 43.98983, 46.00548):
                    d = abs(prec[i] - mz[k] - x)
                    if d <= 0.25:
                        A[0] += d <= 0.03
                        A[1] += d <= 0.15
                        A[2] += d > 0.15
    return A


def one(job):
    r, folder, released, mode, maker = job
    base = os.path.join(folder, "runs", r["unit_key"])
    s, z = pd.read_parquet(base + ".parquet"), np.load(base + ".npz")
    a = {k: z[k] for k in z.files}
    f = spotgates.features(s, a, r["cls"] == "Orbitrap")
    c = spotgates.features(s, a, r["cls"] == "Orbitrap", shift=0.06)          # partners at displaced masses: chance level
    own = neighbour.marks(s, a, maker, mode == "DIA") if maker in neighbour.REACH else set()
    n = s.npk.to_numpy()
    q = np.flatnonzero(n > 0)
    off = np.r_[0, np.cumsum(n[q])].astype(np.int64)
    pm, pi = a["pmz"], a["pit"]
    o = np.lexsort((pm, np.repeat(np.arange(len(q)), n[q])))
    pm, pi = pm[o], pi[o]
    prec = s.mz.to_numpy(float)[q]
    keep, cnt, base_int = K.keep_mask(prec, off, pm, pi, EXCL, REL)
    t = s.iloc[q].drop(columns=["isotope_row", "corrected_name", "evidence"]).reset_index(drop=True)
    for k, v in f.items():
        t["f_" + k] = v[q]
    for k in ("iso_k", "half_ms1", "dimer"):
        t["c_" + k] = c[k][q]
    t["mark_here"] = t.aid.isin(own)
    t["mark"] = t.mark_here if released is None else t.aid.isin(released)
    t["n"] = cnt
    H = np.nan_to_num(a["heights"])
    t["height"] = H.max(1)[q]
    coff = np.r_[0, np.cumsum(cnt)]
    return r["run"], t, pm[keep], pi[keep], pm, pi, _loss_hist(prec, coff, pm[keep], pi[keep]), (s.aid.to_numpy(np.int32), s.mz.to_numpy(float), s.rt.to_numpy(np.float32), H.max(1), np.where(n > 0, np.cumsum(n > 0) - 1, -1))


def group_all(spec, off, mz, it, use, nthr):
    """Representative (row of spec) of every spectrum that is used, -1 otherwise."""
    rep = np.full(len(spec), -1, np.int64)
    prec, npk, dia, ion = spec.mz.to_numpy(), spec.n.to_numpy(), spec.dia.to_numpy(), spec.ion.to_numpy()
    for d in (False, True):
        for p in (1, -1):
            s = np.flatnonzero(use & (dia == d) & (ion == p))
            if not len(s):
                continue
            s = s[np.argsort(prec[s], kind="stable")]
            cnt = npk[s]
            o2 = np.r_[0, np.cumsum(cnt)].astype(np.int64)
            take = np.repeat(off[s] - o2[:-1], cnt) + np.arange(o2[-1])
            m, i = mz[take], it[take]
            fc, fr, fw = K.entropy_frames(o2, m, i, 0.05)
            cap = max(200_000, int(40 * len(s) / nthr))
            while True:
                r = K.same_pairs(prec[s], o2, m, i, o2, fc, fr, fw, WIDTH, TOL, PENALTY, XX, YY, nthr, cap)
                if r[0].max() <= cap:
                    break
                cap = int(r[0].max()) + 1
            a, b, v = K.flat(*r)
            g = K.group(len(s), cnt, a, b, v)
            rep[s] = s[g]
            log("DIA" if d else "DDA", "pos" if p > 0 else "neg", "spectra", len(s), "pairs", len(a), "nodes", len(np.unique(g)))
    return rep


def top(d, column):
    """Most frequent value per node; ties: the alphabetically first."""
    c = d.groupby(["node", column], observed=True).size().reset_index(name="k").sort_values(["node", "k", column], ascending=[True, False, True])
    return c.drop_duplicates("node").set_index("node")[column]


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--to", help="folder for the tables, default --out")
    q.add_argument("--marks")
    q.add_argument("--marked-runs")
    q.add_argument("--workers", type=int, default=8)
    q.add_argument("--threads", type=int, default=16)
    q.add_argument("--only", help="JSON list of unit keys: only these runs (to compare with an earlier count)")
    q.add_argument("--keep-marked", action="store_true", help="do not leave out marked spectra")
    a = q.parse_args()
    to = a.to or a.out
    os.makedirs(to, exist_ok=True)
    runs = pd.read_parquet(os.path.join(a.out, "runs.parquet"))
    ctx = read_json(os.path.join(a.out, "context.json"))
    released, tested = {}, {}
    if a.marks:
        for x in read_tsv(a.marked_runs):
            tested[x["unit_key"]] = x
            released[x["unit_key"]] = set()
        for x in read_tsv(a.marks):
            released[x["unit_key"]].add(int(x["alignment_id"]))
    use = runs[runs.dup_of < 0]
    if a.only:
        use = use[use.unit_key.isin(read_json(a.only))]
    maker, mode, jobs = {}, {}, []
    for r in use.to_dict("records"):
        k = r["unit_key"]
        mode[r["run"]] = ctx[k]["mode"]
        maker[r["run"]] = tested[k]["maker"] if k in tested else {".lcd": "Shimadzu", ".wiff": "SCIEX", ".wiff2": "SCIEX"}.get(ctx[k]["raw"], vendor(r["instrument"]))
        jobs.append((r, a.out, released.get(k) if k in tested else None, mode[r["run"]], maker[r["run"]]))
    T, PM, PI, RM, RI, L, SP = [], [], [], [], [], {}, []
    with cf.ProcessPoolExecutor(a.workers) as x:
        for k, (run, t, m, i, rm, ri, hist, sp) in enumerate(x.map(one, jobs), 1):
            t.insert(0, "run", np.int32(run))
            for c in ("adduct", "name", "formula", "ontology", "ik", "tier", "fit"):
                t[c] = t[c].astype(str)
            T.append(t)
            PM.append(m), PI.append(i), RM.append(rm), RI.append(ri)
            L[run] = hist
            SP.append((np.full(len(sp[0]), run, np.int32),) + sp)
            if k % 100 == 0:
                log(k, "runs", sum(map(len, T)), "MS/MS")
    s = pd.concat(T, ignore_index=True)
    del T
    mz, it, rmz, rit = (np.concatenate(v) for v in (PM, PI, RM, RI))
    log("cleaned", len(s), "MS/MS", len(mz), "peaks")
    # accurate mass or ion trap MS/MS: sharpness of the common small losses, as for the count of unique MS/MS
    A = pd.DataFrame(L, index=["in", "near", "far"]).T.astype(float)
    inst = use.set_index("run").instrument

    def sharp(v):
        e = v["near"] - v["far"] / 0.2 * 0.3
        return (v["in"] - v["far"] / 0.2 * 0.06) / np.maximum(e, 1e-9), e
    val, exc = sharp(A)
    pooled = sharp(A.groupby(inst).sum())[0]
    val = val.where(exc >= 30, inst.map(pooled))
    trap = (inst.str.contains(TRAP_CAPABLE) & (val < 0.46)) | inst.str.contains(HPLC_ONLY)
    runs["mode"], runs["maker"], runs["ion_trap"] = runs.run.map(mode), runs.run.map(maker), runs.run.map(trap.to_dict()).fillna(False).astype(bool)
    s["dia"] = s.run.map(mode).eq("DIA").to_numpy()
    s["trap"] = s.run.map(trap).to_numpy(bool)
    off = np.r_[0, np.cumsum(s.n.to_numpy())].astype(np.int64)
    marked = s.mark.to_numpy() & ~s.trap.to_numpy()
    keep = (s.n.to_numpy() >= MIN_PEAKS) & (True if a.keep_marked else ~marked)
    log("strong marks", int(marked.sum()), "of them in runs without released marks", int(marked[~s.run.map(use.set_index("run").unit_key.isin(list(tested))).to_numpy(bool)].sum()), "spectra used", int(keep.sum()))
    rep = group_all(s, off, mz, it, keep, a.threads)
    lead = np.unique(rep[rep >= 0])
    lead = lead[np.lexsort((lead, s.mz.to_numpy()[lead], -s.ion.to_numpy()[lead]))]          # nodes: positive first, by precursor
    num = np.full(len(s), -1, np.int64)
    num[lead] = np.arange(len(lead))
    s["node"] = np.where(rep >= 0, num[np.maximum(rep, 0)], -1)
    shift = runs["shift"].fillna(0).to_numpy()
    s["mzc"] = s.mz / (1 + shift[s.run] * 1e-6)
    s["study"] = runs.accession.astype("category").cat.codes.to_numpy()[s.run]
    F = spotgates.flags({c[2:]: s[c].to_numpy() for c in s.columns if c.startswith("f_")}, s.adduct.to_numpy())
    C = dict(isotope=s.c_iso_k > 0, half_unit_partner=s.c_half_ms1 > 0, dimer=s.c_dimer > 0)
    for k, v in F.items():
        s["g_" + k] = v
    g = s[s.node >= 0]
    n = pd.DataFrame(dict(lead=lead, ion=s.ion.to_numpy()[lead], dia=s.dia.to_numpy()[lead], npk=s.n.to_numpy()[lead]))
    b = g.groupby("node")
    n["size"], n["runs"], n["studies"], n["mz"], n["rt"] = b.size(), b.run.nunique(), b.study.nunique(), b.mzc.median(), b.rt.median()
    n["trap"] = b.trap.min()
    n["cls"] = runs.cls.to_numpy()[s.run.to_numpy()[lead]]
    n["maker"] = runs.maker.to_numpy()[s.run.to_numpy()[lead]]
    for k in spotgates.FLAGS:
        n["g_" + k] = b["g_" + k].mean()
    n["blank_tested"] = g[g.f_blank_ratio.notna()].groupby("node").size().reindex(n.index).fillna(0).astype(int)
    n["g_blank"] = (g[g.f_blank_ratio.notna()].groupby("node").g_blank.mean()).reindex(n.index).fillna(0.0)
    n["blank_ratio"] = g.groupby("node").f_blank_ratio.median()
    # names
    r = g[(g.tier == "rule") & (g.fit == "yes")]
    r = r.assign(cls_=[lipid_class(x) or "named: " + species(x) for x in r.name], sp_=[species(x) for x in r.name])
    n["rule_class"], n["rule_species"] = top(r, "cls_"), top(r, "sp_")
    n["rule_rows"] = r.groupby("node").size()
    n["rule_misfit"] = g[(g.tier == "rule") & (g.fit != "yes")].groupby("node").size()
    lib = g[g.tier.isin(["strict", "broad"]) & (g.fit != "no")]
    lib = lib.assign(o=(lib.tier == "broad").astype(int)).sort_values(["node", "o", "name", "run"], kind="stable").drop_duplicates("node").set_index("node")
    n["lib_name"], n["lib_tier"], n["lib_fit"], n["lib_ontology"], n["lib_ik"] = lib.name, lib.tier, lib.fit, lib.ontology, lib.ik
    n["silico"] = g[(g.tier == "silico") & (g.fit == "yes")].groupby("node").size()
    for c in ("rule_rows", "rule_misfit", "silico"):
        n[c] = n[c].fillna(0).astype(int)
    for c in ("rule_class", "rule_species", "lib_name", "lib_tier", "lib_fit", "lib_ontology", "lib_ik"):
        n[c] = n[c].fillna("").astype(str)
    for c in ("adduct", "name", "formula", "ontology", "ik", "tier", "fit"):
        s[c] = s[c].astype("category")
    s.drop(columns=["mzc", "study"]).to_parquet(os.path.join(to, "spec.parquet"))
    n.to_parquet(os.path.join(to, "nodes.parquet"))
    runs.to_parquet(os.path.join(to, "runs2.parquet"))

    def cut(off_, m, i, rows):
        c = np.diff(off_)[rows]
        o = np.r_[0, np.cumsum(c)].astype(np.int64)
        t = np.repeat(off_[rows] - o[:-1], c) + np.arange(o[-1])
        return dict(off=o, mz=m[t], it=i[t])
    np.savez(os.path.join(to, "node_peaks.npz"), **cut(off, mz, it, lead))
    np.savez(os.path.join(to, "node_raw.npz"), **cut(np.r_[0, np.cumsum(s.npk.to_numpy())].astype(np.int64), rmz, rit, lead))
    first = np.r_[0, np.cumsum(np.bincount(s.run, minlength=len(runs)))]
    run, aid, smz, srt, sh, row = (np.concatenate(v) for v in zip(*SP))
    np.savez(os.path.join(to, "spots.npz"), run=run, aid=aid, mz=smz, rt=srt, height=sh.astype(np.float32), row=np.where(row >= 0, row + first[run], -1))
    h = hashlib.sha256()
    for c in ("lead", "size", "mz", "rule_class", "g_isotope"):
        h.update(pd.util.hash_pandas_object(n[c], index=False).to_numpy().tobytes())
    h.update(s.node.to_numpy().tobytes())
    out = dict(spots=len(run), ms2=len(s), marked_left_out=int(marked.sum()), fewer_than_3_fragments=int((s.n < MIN_PEAKS).sum()), nodes=len(n), nodes_dda=int((~n.dia).sum()), nodes_dia=int(n.dia.sum()),
               nodes_pos=int((n.ion > 0).sum()), nodes_neg=int((n.ion < 0).sum()), single=int((n["size"] == 1).sum()), in_2_3_10_studies=[int((n.studies >= k).sum()) for k in (2, 3, 10)],
               ion_trap_nodes=int(n.trap.sum()), runs_ion_trap=int(runs.ion_trap.sum()), sha256=h.hexdigest())
    out["spectra_flagged"] = {k: int(v.sum()) for k, v in F.items()}
    out["chance_displaced_masses"] = {k: int(v.sum()) for k, v in C.items()}
    write_json(out, os.path.join(to, "nodes.json"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
