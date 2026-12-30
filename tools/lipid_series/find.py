"""Step 4. Series of nodes without a name, all tests, families, and the ranked table.

  find.py --out FOLDER --to RESULT_FOLDER [--off TEST[,TEST]] [--overrides accession_group.tsv] [--chance chance.json]

Unknown = no lipid rule and no match with a measured library spectrum (in-silico matches are counted, they do not make a node known).
out: series.parquet (every series with the result of every test), members.parquet, families.tsv (ranked), family_members.tsv.gz (family -> node -> study, run, alignment ID),
     joins.tsv, gates.json"""
from __future__ import annotations

import argparse
import collections
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis as A  # noqa: E402
import kernels as K  # noqa: E402
import series as S  # noqa: E402
from edges import COS  # noqa: E402
from files import read_json, read_tsv, write_json  # noqa: E402

BANDS = [("A", 8, 99), ("B", 6, 7), ("C", 4, 5), ("D", 0, 3)]


def points(F):
    """Evidence that an independent reader would accept, one point each. Fixed before the table was seen."""
    return ((F.studies >= 2).astype(int) + (F.studies >= 5) + (F.studies >= 15) + F.both_polarities.astype(int) + ((F.order_pairs >= 10) & (F.order_right >= 0.9)) + (F.order_studies >= 3)
            + F.chain_evidence.astype(int) + (F.compositions >= 8) + (F.shared >= 1) + ((F.blank_tested >= 2) & (F.blank_share < 0.2)) + (F.instrument_makers >= 2)).astype(int)


def band(p):
    return np.select([(p >= a) & (p <= b) for _, a, b in BANDS], [x for x, _, _ in BANDS], "D")


def organism_groups(D, overrides=None):
    table = [(x, r["group"]) for r in read_tsv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "organisms.tsv")) for x in r["names"].split(";")]
    table.sort(key=lambda x: -len(x[0]))
    fixed = {r["accession"]: r["group"] for r in read_tsv(overrides)} if overrides else {}
    out, unknown = {}, set()
    for u, acc in zip(D.runs.unit_key, D.runs.accession):
        g = set()
        for s in D.context[u]["species"]:
            m = next((b for a, b in table if s.lower().startswith(a.lower())), None)
            g.add(m) if m else unknown.add(s)
        out.setdefault(acc, set()).update({fixed[acc]} if acc in fixed else g)
    return {a: ("not stated" if not g else g.pop() if len(g) == 1 else "several") for a, g in out.items()}, sorted(unknown)


def summarise(D, found, fam):
    """One row per family."""
    if not fam:
        return pd.DataFrame()
    Rs, Ts = [], []
    for p, (R, T) in found.items():
        k = R.index[R.passes]
        Rs.append(R.loc[k].assign(series=k, family=[fam[(p, s)] for s in k]))
        t = T[T.series.isin(k)]
        Ts.append(t.assign(polarity=p, family=[fam[(p, s)] for s in t.series]))
    R, T = pd.concat(Rs, ignore_index=True), pd.concat(Ts, ignore_index=True)
    nd = T.node.to_numpy()
    c = D.rptr[nd + 1] - D.rptr[nd]
    own = np.repeat(np.arange(len(T)), c)
    at = np.repeat(D.rptr[nd] - np.r_[0, np.cumsum(c)[:-1]], c) + np.arange(c.sum())
    M = pd.DataFrame(dict(family=T.family.to_numpy()[own], polarity=T.polarity.to_numpy()[own], series=T.series.to_numpy()[own], node=nd[own], c=T.c.to_numpy()[own], u=T.u.to_numpy()[own],
                          run=D.rows.run.to_numpy()[at], alignment_id=D.rows.aid.to_numpy()[at], rt=D.rows.rt.to_numpy()[at]))
    M["study"] = D.runs.accession.to_numpy()[M.run]
    g, r = M.groupby("family"), R.sort_values(["family", "compositions", "spectra"], ascending=[True, False, False], kind="stable")
    F = pd.DataFrame(dict(studies=g.study.nunique(), runs=g.run.nunique(), spectra=g.size(), members=g.node.nunique()))
    big = r.drop_duplicates("family").set_index("family")
    q = R.groupby("family")
    F["series"], F["positive"], F["negative"] = q.size(), q.polarity.agg(lambda v: (v == 1).sum()), q.polarity.agg(lambda v: (v == -1).sum())
    F["both_polarities"] = (F.positive > 0) & (F.negative > 0)
    for x in ("compositions", "carbons", "carbon_span", "unsaturation_span", "mz_min", "mz_max", "maker", "chain_share", "chain_decoy", "chain_p", "rmd", "linked_known", "linked_class", "linked_class_share", "linked_library", "linked_library_lipid", "linked_non_lipid",
              "contaminant_mass", "contaminant_class", "fragment_of_any", "silico", "dia_share", "shared_ions", "shared_losses", "polymer_share"):
        F[x] = big[x]
    F["chain_evidence"] = q.chain_evidence.any()
    F["mass_defect"] = q.mass_defect.any()
    F["shared"] = q.apply(lambda d: (d.shared_ions + d.shared_losses).max(), include_groups=False)
    F["order_pairs"] = q.order_pairs.sum()
    F["order_right"] = q.apply(lambda d: (d.order_right.fillna(0) * d.order_pairs).sum() / max(1, d.order_pairs.sum()), include_groups=False)
    F["order_studies"] = M[D.orders[M.run]].groupby("family").study.nunique()
    F["order_studies"] = F.order_studies.fillna(0).astype(int)
    F["blank_tested"] = q.blank_tested.sum()
    F["blank_share"] = q.apply(lambda d: (d.blank_share.fillna(0) * d.blank_tested).sum() / max(1, d.blank_tested.sum()), include_groups=False)
    F["instrument_makers"] = M.assign(m=D.runs.maker.to_numpy()[M.run]).groupby("family").m.nunique()
    F["points"] = points(F)
    F["band"] = band(F.points)
    return F, M, R, T


def nearest(D, T, F):
    """Known lipid class with the most similar MS/MS (modified cosine, any difference of the precursor up to 300 Da) over the members of the largest series."""
    refs = (D.rule != "") & D.usable & ~np.char.startswith(D.rule.astype(str), "named")
    out = {}
    for p in (1, -1):
        k = np.flatnonzero(D.usable & (D.ion == p))
        k = k[np.argsort(D.lead_mz[k], kind="stable")]
        cnt = np.diff(D.off)[k]
        o = np.r_[0, np.cumsum(cnt)].astype(np.int64)
        t = np.repeat(D.off[k] - o[:-1], cnt) + np.arange(o[-1])
        P = D.lead_mz[k].copy()
        M, W, N = K.top_peaks(o, D.pm[t].astype(np.float32), D.pi[t])
        nb = int((P[-1] + 5) / K.BW) + 1
        F1, L1 = K.postings(P, M, W, N, nb, False), K.postings(P, M, W, N, nb, True)
        pos = np.full(len(D.mz), -1)
        pos[k] = np.arange(len(k))
        t = T[(T.polarity == p)]
        q = np.unique(t.node.to_numpy())
        RJ, RS, _ = K.best_reference(pos[q], P, M, W, N, F1, L1, 0.015, 4, 16, nb, 300.0, refs[k], 3, 0.6)
        for x, j, s in zip(q, RJ, RS):
            out[int(x)] = [(D.rule[k[b]], float(v)) for b, v in zip(j, s) if b >= 0]
    rows = {}
    for f, g in T.groupby("family"):
        n, best = collections.Counter(), collections.defaultdict(list)
        for x in g.node:
            for c, v in {c: v for c, v in reversed(out[int(x)])}.items():
                n[c] += 1
                best[c].append(v)
        if n:
            c = min(n, key=lambda c: (-n[c], -np.median(best[c]), c))
            rows[f] = (c, n[c] / g.node.nunique(), float(np.median(best[c])))
    x = pd.DataFrame(rows, index=["nearest_class", "nearest_share", "nearest_score"]).T
    return F.join(x)


def chains(D, T):
    """Fatty acids whose ions or losses reach 5 % of the base peak in >= 2 compositions of the family, as n:m."""
    from masses import FATTY_ACIDS
    out = {}
    for f, g in T.groupby("family"):
        seen = collections.defaultdict(set)
        for x, p, c, u in zip(g.node, g.polarity, g.c, g.u):
            a, b = D.off[x], D.off[x + 1]
            v, w, m = D.pm[a:b] / D.factor[x], D.pi[a:b] / D.pi[a:b].max(), D.mz[x]
            v = v[w >= 0.05]
            ppm = 5e-6 if D.orbitrap[x] else 1e-5
            for t, (name, loss, targets) in enumerate(S.CHAIN_IONS[p]):
                if name == "sphingoid base" or not len(v):
                    continue
                e = np.abs((m - v if loss else v)[None, :] - targets[:, None]).min(1)
                for i in np.flatnonzero(e <= (max(m * ppm, 0.0015) if loss else np.maximum(targets * ppm, 0.001))):
                    seen["%d:%d" % FATTY_ACIDS[i]].add((c, u))
        out[f] = ",".join(sorted((k for k, v in seen.items() if len(v) >= 2), key=lambda k: -len(seen[k]))[:12])
    return pd.Series(out, dtype=object)


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--off", default="")
    q.add_argument("--overrides")
    q.add_argument("--chance", help="chance.json of evaluate.py: share of families by chance, per band, for the table")
    q.add_argument("--non-lipid", help="non_lipid.json of evaluate.py: share of families that are other compounds, per band, for the table")
    a = q.parse_args()
    os.makedirs(a.to, exist_ok=True)
    f = lambda x: os.path.join(a.to, x)  # noqa: E731
    t0 = time.time()
    off = [x for x in a.off.split(",") if x]
    assert set(off) <= set(S.NODE_GATES + S.SERIES_GATES), off
    D = A.Data(a.out)
    print("[%4.0f s]" % (time.time() - t0), "unknown nodes", int(D.unknown.sum()), "with an in-silico name", int((D.unknown & (D.nodes.silico > 0)).sum()), flush=True)
    found, counts = {}, dict(nodes=len(D.mz), usable=int(D.usable.sum()), unknown_nodes=int(D.unknown.sum()), unknown_with_in_silico_name=int((D.unknown & (D.nodes.silico > 0)).sum()),
                             lipid_mass_defect_ppm=[float(x) for x in D.rmd])
    for p in (1, -1):
        R, T, c = A.analyse(D, p, D.unknown, off=off)
        found[p] = (R, T)
        counts["positive" if p > 0 else "negative"] = c
        print("[%4.0f s]" % (time.time() - t0), p, c, flush=True)
    fam, joins = A.families(D, found)
    F, M, R, T = summarise(D, found, fam)
    F = nearest(D, T, F).join(chains(D, T).rename("chains"))
    groups, unread = organism_groups(D, a.overrides)
    if unread:
        print("species without a group:", unread)
    x = M.assign(g=M.study.map(groups)).groupby(["family", "g"]).study.nunique().unstack(fill_value=0)
    F["organisms"] = [", ".join(f"{c} {v}" for c, v in sorted(r.items(), key=lambda z: (-z[1], z[0])) if v) for r in x.reindex(F.index).to_dict("records")]
    F["close_class"] = (F.nearest_share.fillna(0).astype(float) >= S.HALF_SHARE) & (F.nearest_score.fillna(0).astype(float) >= COS)
    if a.chance:
        z = read_json(a.chance)["bands"]
        F["false_share_spacing"] = F.band.map(lambda b: z[b]["false_share_spacing"])
    if a.non_lipid:
        z = read_json(a.non_lipid)["bands"]
        F["false_share_non_lipid"] = F.band.map(lambda b: z[b]["false_share_non_lipid"])
    if a.chance and a.non_lipid:
        F["false_share"] = 1 - (1 - F.false_share_spacing) * (1 - F.false_share_non_lipid)
    F = F.reset_index().sort_values(["points", "studies", "compositions", "spectra", "family"], ascending=[False, False, False, False, True], kind="stable")
    F.insert(0, "rank", np.arange(1, len(F) + 1))
    F.round(4).to_csv(f("families.tsv"), sep="\t", index=False)
    M["unit_key"] = D.runs.unit_key.to_numpy()[M.run]
    M.merge(F[["family", "rank"]]).sort_values(["rank", "polarity", "series", "c", "u", "study", "unit_key", "alignment_id"]).drop(columns="run").to_csv(f("family_members.tsv.gz"), sep="\t", index=False, compression=dict(method="gzip", mtime=0))
    pd.concat([v[0].reset_index() for v in found.values()], ignore_index=True).to_parquet(f("series.parquet"))
    pd.concat([v[1].assign(polarity=p) for p, v in found.items()], ignore_index=True).to_parquet(f("members.parquet"))
    pd.DataFrame(joins, columns=["i", "j", "why", "form", "compositions"]).to_csv(f("joins.tsv"), sep="\t", index=False)
    counts["families"] = len(F)
    counts["families_by_band"] = F.band.value_counts().sort_index().to_dict()
    counts["joins"] = dict(collections.Counter(x[2] for x in joins))
    counts["families_in_2_studies"] = int((F.studies >= 2).sum())
    x = x.reindex(F.family) > 0
    sets = {"all": np.ones(len(F), bool), "chain ions": F.chain_evidence.to_numpy(bool), "no close class": ~F.close_class.to_numpy(bool), "no close class, chain ions": (F.chain_evidence & ~F.close_class).to_numpy(bool),
            "no close class, bands A to C": (~F.close_class & (F.band != "D")).to_numpy(bool)}
    counts["families_without_a_class"] = {k: int(v.sum()) for k, v in sets.items()}
    counts["by_organism_group"] = {c: dict(studies=sum(g == c for g in groups.values()), **{k: int((x[c].to_numpy() & v).sum()) for k, v in sets.items()},
                                           **{"only here, " + k: int((x[c].to_numpy() & (x.sum(axis=1) == 1).to_numpy() & v).sum()) for k, v in sets.items() if k in ("all", "no close class")}) for c in x.columns}
    # how often do series that pass every other test fail at the blank, where the study has blanks?
    B = pd.concat([v[0] for v in found.values()])
    B = B[B.fails.isin(["", "blank"]) & (B.blank_tested >= B.compositions / 2)]
    counts["blank"] = dict(series_tested=len(B), series_at_blank_level=int((B.fails == "blank").sum()), families_without_a_blank=int((F.blank_tested == 0).sum()))
    write_json(counts, f("gates.json"), indent=1)
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main()
