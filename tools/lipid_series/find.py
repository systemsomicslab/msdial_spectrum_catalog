"""Step 4. Series of nodes without a name, all tests, families, and the ranked table.

  find.py --out FOLDER --to RESULT_FOLDER [--off TEST[,TEST]] [--overrides accession_group.tsv] [--chance chance.json ...] [--non-lipid non_lipid.json] [--background background.json] [--neighbours FOLDER]

Unknown = no lipid rule and no match with a measured library spectrum (in-silico matches are counted, they do not make a node known).
out: series.parquet (every series with the result of every test), members.parquet, families.tsv (ranked), family_members.tsv.gz (family -> node -> study, run, alignment ID),
     joins.tsv, gates.json

Strict candidates (column strict): chain ions, no close known class, blank tested and passed, not DIA negative, band A to C. Wider set (column wide): bands A and B, not DIA negative."""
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
            + F.chain_evidence.astype(int) + (F.compositions >= 8) + (F.shared >= 1) + blank_point(F) + (F.instrument_makers >= 2)).astype(int)


def blank_point(F):
    return ((F.blank_tested >= 2) & (F.blank_share < 0.2)).astype(int)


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
    F["blank_status"] = np.where(q.blank_ok.any(), "passed", np.where(F.blank_tested > 0, "partly", "not tested"))
    # DIA negative series miss the chance level of 10 %: a family of nothing else is out of every headline count, and they lend no evidence to the strict set
    sound = R[~R.dia_negative.astype(bool)].groupby("family")
    F["dia_negative"] = q.dia_negative.all()
    F["sound_chains"], F["sound_blank"] = [v.any().reindex(F.index).fillna(False).astype(bool) for v in (sound.chain_evidence, sound.blank_ok)]
    F["instrument_makers"] = M.assign(m=D.runs.maker.to_numpy()[M.run]).groupby("family").m.nunique()
    F["points"] = points(F)
    F["band"] = band(F.points)
    F["band_without_blank"] = band(F.points - blank_point(F))
    F["wide"] = F.band.isin(["A", "B"]) & ~F.dia_negative
    return F, M, R, T


def candidates(F):
    """The strict set. It needs the nearest known class."""
    F["close_class"] = (F.nearest_share.fillna(0).astype(float) >= S.HALF_SHARE) & (F.nearest_score.fillna(0).astype(float) >= COS)
    F["strict"] = F.sound_chains & ~F.close_class & F.sound_blank & ~F.dia_negative & F.band.isin(["A", "B", "C"])
    return F


def group_of(F):
    """The groups that get a false share of their own."""
    return pd.Series(np.where(F.dia_negative, "DIA negative", F.band), index=F.index)


def nearest(D, T, F):
    """Known lipid class with the most similar MS/MS (modified cosine, any difference of the precursor up to 300 Da) over the members of the largest series."""
    refs = (D.rule != "") & D.usable & ~np.char.startswith(D.rule.astype(str), "named")
    out = {}
    store = D.__dict__.setdefault("_nearest", {})          # the index of the spectra is the same for every list
    for p in (1, -1):
        q = np.unique(T.node.to_numpy()[T.polarity.to_numpy() == p])
        if not len(q):
            continue
        if p not in store:
            k = np.flatnonzero(D.usable & (D.ion == p))
            k = k[np.argsort(D.lead_mz[k], kind="stable")]
            P, (M, W, N) = D.lead_mz[k].copy(), [x[k] for x in D.top]
            nb = int((P[-1] + 5) / K.BW) + 1
            pos = np.full(len(D.mz), -1)
            pos[k] = np.arange(len(k))
            store[p] = k, P, M, W, N, K.postings(P, M, W, N, nb, False), K.postings(P, M, W, N, nb, True), nb, pos
        k, P, M, W, N, F1, L1, nb, pos = store[p]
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
    x = pd.DataFrame(rows, index=["nearest_class", "nearest_share", "nearest_score"]).T if rows else pd.DataFrame(columns=["nearest_class", "nearest_share", "nearest_score"])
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


def lipid_neighbours(D, T, folder):
    """Per family: members with an annotated lipid among their neighbours in the network, and the classes of these lipids (members per class).

    folder: n_edges_pos.parquet and n_edges_neg.parquet with the columns node_a, node_b, rule_B, coeluting. Used: rule B, not co-eluting, both precursors >= 400 (below, a neighbour says
    little about the structure). A pair with two known, different adducts is left out. MS-DIAL writes [M+H]+ or [M-H]- also when it knows nothing: an unnamed node with these has no known adduct.
    It is evidence for 'same class or shared substructure', nothing more: a column of the table, no test and no point."""
    s = pd.read_parquet(os.path.join(D.folder, "spec.parquet"), columns=["node", "adduct"])
    s = s[s.node >= 0].assign(adduct=lambda v: v.adduct.astype(str))
    c = s.groupby(["node", "adduct"]).size().reset_index(name="k").sort_values(["node", "k", "adduct"], ascending=[True, False, True]).drop_duplicates("node")
    adduct = np.full(len(D.mz), "", dtype=object)
    adduct[c.node] = c.adduct
    named = (D.rule != "") | (D.lib != "")
    adduct[~named & np.isin(adduct.astype(str), ["[M+H]+", "[M-H]-"])] = ""
    lipid = D.label == "lipid"
    cls = np.where(D.rule != "", D.rule, D.nodes.lib_ontology.to_numpy(dtype=object))
    member = np.zeros(len(D.mz), bool)
    member[T.node] = True
    out = []
    for x in ("pos", "neg"):
        e = pd.read_parquet(os.path.join(folder, f"n_edges_{x}.parquet"), columns=["node_a", "node_b", "rule_B", "coeluting"])
        e = e[e.rule_B.astype(bool) & ~e.coeluting.astype(bool)]
        a, b = np.r_[e.node_a, e.node_b], np.r_[e.node_b, e.node_a]
        k = member[a] & lipid[b] & (D.lead_mz[a] >= 400) & (D.lead_mz[b] >= 400)
        out.append(pd.DataFrame(dict(node=a[k], other=b[k])))
    e = pd.concat(out, ignore_index=True)
    x, y = adduct[e.node], adduct[e.other]
    e["same"] = (x == y) & (x != "")
    e = e[e.same.to_numpy() | (x == "") | (y == "")]
    e["cls"] = cls[e.other]
    e = T[["family", "node"]].drop_duplicates().merge(e, on="node")
    g = e.groupby("family")
    r = pd.DataFrame(dict(neighbour_members=g.node.nunique(), neighbour_members_same_adduct=e[e.same].groupby("family").node.nunique()))
    r["neighbour_classes"] = {f: ", ".join(f"{c} {n}" for c, n in sorted(v.groupby("cls").node.nunique().items(), key=lambda z: (-z[1], z[0]))[:6]) for f, v in g}
    t = T[["family", "node"]].drop_duplicates()
    r = r.reindex(np.unique(T.family))
    r.insert(0, "members_from_400", t[D.lead_mz[t.node] >= 400].groupby("family").size().reindex(r.index))
    for c in r.columns[:3]:
        r[c] = r[c].fillna(0).astype(int)
    return r.fillna({"neighbour_classes": ""})


DRAWS = 20_000


def false_share(F, chance, other, background):
    """Expected share of the families that are no lipid compounds of their own, per group, with a range (5th to 95th percentile of the draws).

    Parts, combined as if they were independent: families at wrong spacings; background among the families whose blank was not tested (share at blank level of the families that
    can be tested and pass everything else, per band without the point for the blank); compounds that are not lipids (one share for all groups; the doubtful families
    count half, in the range their weight runs from 0 to 1)."""
    rng = np.random.default_rng(11)

    def beta(k, n):
        return rng.beta(k + 0.5, n - k + 0.5, DRAWS)
    base = {b: (background[b]["at_blank_level"], background[b]["tested"]) for b, _, _ in BANDS}
    draw = {b: beta(*v) for b, v in base.items()}
    out = {}
    sets = {g: group_of(F) == g for g in [b for b, _, _ in BANDS] + ["DIA negative"]}
    sets.update({"all but DIA negative": ~F.dia_negative, "wide": F.wide, "strict": F.strict})
    for name, k in sets.items():
        n = int(k.sum())
        if not n:
            continue
        o = other["with chain ions" if name == "strict" else "all"]
        w = rng.random(DRAWS)
        c = [sum(x[name]["wrong"]) for x in chance], [len(x[name]["wrong"]) for x in chance]
        open_ = F[k & (F.blank_status != "passed")].band_without_blank.value_counts()
        part = dict(chance=min(1.0, sum(c[0]) / sum(c[1]) / n), background=sum(v * base[b][0] / max(1, base[b][1]) for b, v in open_.items()) / n,
                    other_compounds=(other_ := (o["certain"] + 0.5 * o["doubtful"]) / max(1, o["named"])))
        x = np.minimum(1.0, rng.gamma(sum(c[0]) + 0.5, 1 / sum(c[1]), DRAWS) / n)
        y = sum((v * draw[b] for b, v in open_.items()), np.zeros(DRAWS)) / n
        z = 1 - (1 - x) * (1 - y) * (1 - beta(o["certain"] + w * o["doubtful"], o["named"]))
        total = 1 - (1 - part["chance"]) * (1 - part["background"]) * (1 - other_)
        out[name] = dict(families=n, blank_not_passed=int(open_.sum()), **{a: round(float(b), 4) for a, b in part.items()}, false_share=round(float(total), 3), low=round(float(np.percentile(z, 5)), 3), high=round(float(np.percentile(z, 95)), 3))
    return out


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--off", default="")
    q.add_argument("--overrides")
    q.add_argument("--chance", nargs="+", help="chance.json of evaluate.py, one or more sets of wrong spacings")
    q.add_argument("--non-lipid", help="non_lipid.json of evaluate.py: share of families that are other compounds")
    q.add_argument("--background", help="background.json of evaluate.py: share at blank level where a blank exists. With these three files the table gets the false share of its band")
    q.add_argument("--neighbours", help="folder with the pairs of the molecular network, for the columns on annotated lipid neighbours")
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
    F = candidates(F)
    if a.neighbours:
        F = F.join(lipid_neighbours(D, T, a.neighbours))
    if a.chance and a.non_lipid and a.background:
        z = counts["false_share"] = false_share(F, [read_json(x)["bands"] for x in a.chance], read_json(a.non_lipid)["pooled"], read_json(a.background)["bands"])
        g = group_of(F)
        F["false_share"], F["false_share_low"], F["false_share_high"] = [g.map(lambda b: z[b][c]) for c in ("false_share", "low", "high")]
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
    # headline counts: DIA negative families are left out
    h = ~F.dia_negative
    sets = {k: v.to_numpy(bool) for k, v in {"all": h, "chain ions": h & F.chain_evidence, "no close class": h & ~F.close_class, "no close class, chain ions": h & F.chain_evidence & ~F.close_class,
                                             "wide: bands A and B": F.wide, "wide, no close class": F.wide & ~F.close_class, "strict candidates": F.strict}.items()}
    counts["dia_negative_families"] = int(F.dia_negative.sum())
    counts["dia_negative_series"] = int(R.dia_negative.sum())
    counts["blank_status"] = F.blank_status.value_counts().sort_index().to_dict()
    polarity = np.where(F.both_polarities, "both", np.where(F.positive > 0, "positive", "negative"))
    counts["headline"] = {k: dict(families=int(v.sum()), **{c: int((polarity[v] == c).sum()) for c in ("positive", "negative", "both")}, bands=F.band[v].value_counts().sort_index().to_dict(),
                                  studies=dict(one=int((F.studies[v] == 1).sum()), two_to_four=int(F.studies[v].between(2, 4).sum()), five_or_more=int((F.studies[v] >= 5).sum()), median=float(F.studies[v].median()) if v.any() else None,
                                               most=int(F.studies[v].max()) if v.any() else 0), blank=F.blank_status[v].value_counts().sort_index().to_dict(),
                                  **({"with a lipid neighbour": int((F.neighbour_members[v] > 0).sum()), "lipid neighbour for half of the members": int((F.neighbour_members[v] >= S.HALF_SHARE * F.members[v]).sum()),
                                      "with a lipid neighbour of the same, known adduct": int((F.neighbour_members_same_adduct[v] > 0).sum())} if a.neighbours else {})) for k, v in sets.items()}
    counts["by_organism_group"] = {c: dict(studies=sum(g == c for g in groups.values()), **{k: int((x[c].to_numpy() & v).sum()) for k, v in sets.items()},
                                           **{"only here, " + k: int((x[c].to_numpy() & (x.sum(axis=1) == 1).to_numpy() & v).sum()) for k, v in sets.items() if k in ("all", "no close class", "strict candidates")}) for c in x.columns}
    # how often do series that pass every other test fail at the blank, where the study has blanks?
    B = pd.concat([v[0] for v in found.values()])
    B = B[B.fails.isin(["", "blank"]) & (B.blank_tested >= B.compositions / 2)]
    counts["blank"] = dict(series_tested=len(B), series_at_blank_level=int((B.fails == "blank").sum()), families_without_a_blank=int((F.blank_tested == 0).sum()))
    write_json(counts, f("gates.json"), indent=1)
    print(json.dumps(counts, indent=1))


if __name__ == "__main__":
    main()
