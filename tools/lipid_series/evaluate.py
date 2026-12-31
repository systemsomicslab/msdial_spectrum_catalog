"""Step 5. Tests that can fail.

  evaluate.py --out FOLDER --to RESULT_FOLDER --what limits|chance|hidden|non-lipid|background|gates

limits     measured basis of the limits, on named compounds and on all nodes, never on the list: height correlation of two ions of one lipid, series of named lipids in a second
           ion form, partners on the lattice by accident.
chance     the same search with wrong spacings instead of CH2. The spacings lie >= 2.5 mDa from CH2 exchanged for N, for O (with H2) and for 13C, and from
           O for NH2; exchanges of S or of two atoms can come closer (1.3 to 2.3 mDa), which makes the chance level too high, not too low. Per polarity, maker, size and rank band; also co-elution joins at displaced masses.
hidden     every lipid class of MS-DIAL is hidden in turn together with its relatives (same head group: acyl, O-, P-, any hydroxyl number); is its series found again?
non-lipid  nodes that measured library spectra name as something else than a lipid (mass fits) are treated as unknown: how many of their series pass?
background families that can be tested against blanks and pass everything else: how many are at blank level, per band?
gates      every test switched off in turn"""
from __future__ import annotations

import argparse
import collections
import copy
import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis as A  # noqa: E402
import find  # noqa: E402
from files import write_json  # noqa: E402
from masses import CH2, H2, lipid_class  # noqa: E402
import series as S  # noqa: E402

SHIFTS = [0.4, -0.4, 0.8, -0.8]          # min
COELUTION = ("other_ion_form", "ion_of_named_class", "in_source")
WRONG = [0.0090, 0.0155, 0.0200, 0.0265, 0.0315, 0.0390, -0.0090, -0.0155, -0.0200, -0.0265, -0.0315, -0.0390]
SIZES = [("4", 4, 4), ("5", 5, 5), ("6-7", 6, 7), ("8-10", 8, 10), ("11-20", 11, 20), (">20", 21, 10 ** 6)]


def relatives(c):
    return re.sub(r" (?:[OP]-|;O\d+)", "", c)


def split(R, column):
    return R[column].value_counts().to_dict() if len(R) else {}


def size_of(R):
    return pd.Series(np.select([(R.compositions >= a) & (R.compositions <= b) for _, a, b in SIZES], [x for x, _, _ in SIZES], ""), index=R.index)


def rows_of(D, active, delta=0.0, nearest=False, **k):
    found = {p: A.analyse(D, p, active, delta, **k)[:2] for p in (1, -1)}
    some = {p: v for p, v in found.items() if len(v[0])}
    fam = A.families(D, some)[0] if some else {}
    if not fam:
        return found, pd.DataFrame(columns=["band", "points", "studies", "dia_negative", "wide", "strict"])
    F, _, _, T = find.summarise(D, some, fam)
    return found, find.candidates(find.nearest(D, T, F)) if nearest else F


BY = [b for b, _, _ in find.BANDS] + ["DIA negative", "all but DIA negative", "wide", "strict"]


def groups_of(F):
    """Families per group of the false share."""
    g = find.group_of(F) if len(F) else pd.Series(dtype=object)
    out = {b: int((g == b).sum()) for b in BY[:5]}
    return dict(out, **{"all but DIA negative": int((~F.dia_negative.astype(bool)).sum()), "wide": int(F.wide.sum()), "strict": int(F.strict.sum())})


def chance(D, log, wrong=WRONG):
    table, bands = [], []
    for d in [0.0] + wrong:
        found, F = rows_of(D, D.unknown, d, nearest=True)
        for p, (R, _) in found.items():
            pol = "positive" if p > 0 else "negative"
            k = R[R.passes] if len(R) else pd.DataFrame(columns=["maker", "compositions", "chain_evidence", "studies", "dia_share"])
            for what, v in (("all", {"all": len(k)}), ("before the tests of a series", {"all": len(R)}), ("maker", split(k, "maker")), ("compositions", size_of(k).value_counts().to_dict() if len(k) else {}),
                            ("chain ions", split(k, "chain_evidence")), ("studies", {">=2": int((k.studies >= 2).sum()), "1": int((k.studies < 2).sum())}),
                            ("acquisition", {"DIA": int((k.dia_share >= 0.5).sum()), "DDA": int((k.dia_share < 0.5).sum())})):
                table += [dict(spacing=d, polarity=pol, by=what, group=str(g), series=int(n)) for g, n in v.items()]
        bands.append(dict(spacing=d, families=len(F), **groups_of(F)))
        log("spacing CH2 %+.4f" % d, "families", len(F), {b: bands[-1][b] for b in BY})
    T = pd.DataFrame(table)
    g = T.assign(kind=np.where(T.spacing == 0, "true", "wrong")).groupby(["by", "group", "polarity", "kind"]).series.sum().unstack(fill_value=0)
    g["wrong"] = g.wrong / len(wrong)
    w = T[T.spacing != 0].groupby(["by", "group", "polarity", "spacing"]).series.sum().unstack(fill_value=0).reindex(columns=wrong, fill_value=0)
    g["wrong_max"] = w.max(axis=1).reindex(g.index).fillna(0)
    g["share"] = g.wrong / g["true"]
    B = pd.DataFrame(bands).set_index("spacing")
    b = {x: dict(families=int(B.loc[0.0, x]), wrong=[int(v) for v in B.drop(0.0)[x]], wrong_mean=float(B.drop(0.0)[x].mean()), wrong_max=int(B.drop(0.0)[x].max()),
                 false_share_spacing=round(float(B.drop(0.0)[x].mean() / max(1, B.loc[0.0, x])), 4)) for x in BY}
    # joins between ions of one compound: at displaced masses and displaced retention times
    found = {p: A.analyse(D, p, D.unknown)[:2] for p in (1, -1)}
    j = {}
    for name, k in (("true", {}), ("mass + 0.0113", dict(mass_shift=0.0113)), ("mass - 0.0113", dict(mass_shift=-0.0113)), ("mass + 0.0205", dict(mass_shift=0.0205)), *[("time %+.1f min" % t, dict(rt_shift=t)) for t in SHIFTS]):
        fam, joins = A.families(D, found, **k)
        j[name] = dict(families=len(set(fam.values())), **{w: len({x[:2] for x in joins if x[2] == w}) for w in ("ion form", "fragment", "companion", "polarity", "same lattice")})
        log("joins", name, j[name])
    # co-elution with known compounds: chance level of other_ion_form, ion_of_named_class and in_source
    c = {}
    for name, t in [("true", 0.0)] + [("time %+.1f min" % t, t) for t in SHIFTS]:
        r = [A.analyse(D, p, D.unknown, rt_shift=t)[0] for p in (1, -1)]
        c[name] = {g: int(sum(x[g].sum() for x in r)) for g in COELUTION}
        c[name].update({"only " + g: int(sum((x.fails == g).sum() for x in r)) for g in COELUTION})
        log("co-elution with known compounds", name, c[name])
    return g.reset_index(), dict(bands=b, joins=j, coelution=c, spacings=wrong)


def hidden(D, log):
    rule, out, groups = D.rule, [], class_groups(D)
    sp = D.nodes.rule_species.to_numpy(dtype=object)
    for g, classes in groups.items():
        mask = np.isin(rule.astype(str), list(classes))
        for p in (1, -1):
            m = mask & D.usable & (D.ion == p)
            if m.sum() < S.MIN_COMPOSITIONS:
                continue
            hid = rule.copy()
            hid[mask] = ""
            R, T, first = A.analyse(D, p, D.unknown | (mask & D.usable), hide=classes, only=mask, rule=hid)
            T0 = S.find(D.E[p], D.mz, D.ntol, (D.unknown | (mask & D.usable)) & (D.ion == p))
            for c in sorted(classes):
                own = (rule == c) & D.usable & (D.ion == p)
                n = int(own.sum())
                species = {sp[x] for x in np.flatnonzero(own)}
                if len(species) < S.MIN_COMPOSITIONS:
                    continue
                r = dict(polarity="positive" if p > 0 else "negative", group=g, cls=c, nodes=n, species=len(species), series_before=0, series_after=0, series_pass=0, nodes_in_passing=0, own_share=np.nan, fails="", largest=0)

                def main_class(t):
                    if not len(t):
                        return pd.Series(dtype=float)
                    q = t.assign(o=own[t.node]).groupby("series").o.mean()
                    return q[q >= 0.5]
                r["series_before"] = len(main_class(T0))
                if len(T):
                    q = main_class(T)
                    r["series_after"] = len(q)
                    ok = q.index[R.passes.reindex(q.index)]
                    t = T[T.series.isin(ok)]
                    r["series_pass"] = len(ok)
                    r["nodes_in_passing"] = int(own[t.node].sum())
                    r["species_in_passing"] = len({sp[x] for x in t.node if own[x]})
                    r["own_share"] = float(own[t.node].mean()) if len(t) else np.nan
                    r["group_share"] = float(mask[t.node].mean()) if len(t) else np.nan
                    r["largest"] = int(R.compositions.reindex(ok).max()) if len(ok) else 0
                    r["order_right"] = float(R.order_right.reindex(q.index).median()) if len(q) else np.nan
                    r["fails"] = ";".join(f"{a} {b}" for a, b in collections.Counter(x for v in R.fails.reindex(q.index) for x in v.split(",") if x).most_common(4))
                out.append(r)
        log(g, len(classes), "classes")
    H = pd.DataFrame(out)
    H["found"] = H.series_pass > 0
    H["recall"] = H.nodes_in_passing / H.nodes
    return H


def long_chain(D):
    """Per node: the formula of the matched library compound is that of a long-chain compound (>= 14 C, H/C >= 1.5); there is a formula."""
    s = pd.read_parquet(os.path.join(D.folder, "spec.parquet"), columns=["node", "tier", "fit", "formula"])
    s = s[(s.node >= 0) & s.tier.astype(str).isin(["strict", "broad"]) & (s.fit.astype(str) == "yes")]
    s = s.assign(formula=s.formula.astype(str), strict=s.tier.astype(str) == "strict")
    s = s[s.formula.str.fullmatch(r"(?:[A-Z][a-z]?\d*)+")]
    c = s.groupby(["node", "strict", "formula"]).size().reset_index(name="k").sort_values(["node", "strict", "k", "formula"], ascending=[True, False, False, True]).drop_duplicates("node")
    long, has = np.zeros(len(D.mz), bool), np.zeros(len(D.mz), bool)
    for x, f in zip(c.node, c.formula):
        n = collections.Counter()
        for e, k in re.findall(r"([A-Z][a-z]?)(\d*)", f):
            n[e] += int(k or 1)
        has[x], long[x] = n["C"] > 0, n["C"] >= 14 and n["H"] >= 1.5 * n["C"]
    return long, has


def background(D, log):
    """Families that can be tested against blanks (one series with blanks for half of its compositions) and pass everything else, by band without the point for the blank."""
    found = {p: A.analyse(D, p, D.unknown, off=("blank",))[:2] for p in (1, -1)}
    found = {p: v for p, v in found.items() if len(v[0])}
    F, _, R, _ = find.summarise(D, found, A.families(D, found)[0])
    can = R[R.blank_tested >= S.HALF_SHARE * R.compositions].groupby("family").blank.agg(["size", "sum"]).reindex(F.index)
    F["can"], F["at_blank"] = can["size"] > 0, can["sum"] >= 0.5 * can["size"]
    F = F[~F.dia_negative]
    out = {b: dict(tested=int((k & F.can).sum()), at_blank_level=int((k & F.can & F.at_blank).sum())) for b, _, _ in find.BANDS for k in [F.band_without_blank == b]}
    out.update({n: dict(tested=int((k & F.can).sum()), at_blank_level=int((k & F.can & F.at_blank).sum())) for n, k in (("all", F.can), ("with chain ions", F.chain_evidence), ("mass defect only", ~F.chain_evidence))})
    log(out)
    # the same test on series of named lipids: its false alarms
    n = collections.Counter()
    for classes in class_groups(D).values():
        mask = np.isin(D.rule.astype(str), list(classes)) & D.usable
        rule = D.rule.copy()
        rule[mask] = ""
        for p in (1, -1):
            if (mask & (D.ion == p)).sum() >= S.MIN_COMPOSITIONS:
                R, _, _ = A.analyse(D, p, mask, rule=rule, hide=classes)
                if len(R):
                    k = R[R.fails.isin(["", "blank"]) & (R.blank_tested >= S.HALF_SHARE * R.compositions)]
                    n["tested"] += len(k)
                    n["at_blank_level"] += int((k.fails == "blank").sum())
    log("series of named lipids", dict(n))
    return dict(bands=out, series_of_named_lipids=dict(n))


def class_groups(D):
    rule = D.rule.astype(str)
    groups = collections.defaultdict(set)
    for c in np.unique(rule[(rule != "") & ~np.char.startswith(rule, "named")]):
        groups[relatives(c)].add(c)
    return dict(sorted(groups.items()))


def limits(D, log):
    out = {}
    # 1. two ion forms of one named lipid in one run, within 0.05 min, against two named lipids of different classes
    s = pd.read_parquet(os.path.join(D.folder, "spec.parquet"), columns=["run", "rt", "mz", "adduct", "tier", "fit", "name", "node"])
    s = s[(s.tier.astype(str) == "rule") & (s.fit.astype(str) == "yes")]
    s["row"], s["adduct"], s["name"] = s.index.to_numpy(), s.adduct.astype(str), s.name.astype(str)
    s = s.sort_values(["run", "rt", "row"], kind="stable")
    ptr = np.searchsorted(s.run.to_numpy(), np.arange(len(D.runs) + 1))
    a, b = S.coeluting(s.run.to_numpy(), s.rt.to_numpy(float), ptr, s.rt.to_numpy(float))
    z = a < b
    a, b = a[z], b[z]
    name, ad, row = s.name.astype("category").cat.codes.to_numpy(), s.adduct.astype("category").cat.codes.to_numpy(), s.row.to_numpy()
    cl = s.name.map({x: relatives(lipid_class(x)) for x in s.name.unique()}).astype("category").cat.codes.to_numpy()
    r = S.profile_r(row[a], row[b], D.hptr, D.h)
    ok = np.isfinite(r)
    for n, k in (("two ion forms of one lipid", (name[a] == name[b]) & (ad[a] != ad[b])), ("two lipids of different classes", cl[a] != cl[b])):
        v = r[ok & k]
        out[n] = dict(pairs=int(k.sum()), tested=len(v), quantiles_10_25_50_75_90=[round(float(x), 3) for x in np.quantile(v, [0.1, 0.25, 0.5, 0.75, 0.9])] if len(v) else [], share_from_limit=round(float((v >= S.PROFILE_R).mean()), 4) if len(v) else None,
                      share_from_08=round(float((v >= 0.8).mean()), 4) if len(v) else None)
        log(n, out[n])
    # 2. series of a named class in one ion form, its names in this ion form hidden: does the test find the other ion form?
    adduct = s.groupby(["node", "adduct"]).size().reset_index(name="k").sort_values(["node", "k", "adduct"], ascending=[True, False, True]).drop_duplicates("node").set_index("node").adduct
    node_adduct = np.full(len(D.mz), "", dtype=object)
    node_adduct[adduct.index] = adduct.to_numpy()
    rule, n = D.rule.astype(str), collections.Counter()
    E = copy.copy(D)
    for c in np.unique(rule[(rule != "") & ~np.char.startswith(rule, "named")]):
        for p in (1, -1):
            own = (rule == c) & D.usable & (D.ion == p)
            forms = [x for x in np.unique(node_adduct[own].astype(str)) if x]
            if len(forms) < 2:
                continue
            for f in forms:
                mask = own & (node_adduct == f)
                if mask.sum() < S.MIN_COMPOSITIONS or (own & ~mask).sum() < S.MIN_COMPOSITIONS:
                    continue
                k = ~mask[D.allnode[D.known_row]]
                E.known_row, E.kclass, E.kadd = D.known_row[k], D.kclass[k], D.kadd[k]
                E.kptr = np.searchsorted(E.allrun[E.known_row], np.arange(len(D.runs) + 1))
                hid = D.rule.copy()
                hid[mask] = ""
                R, _, _ = A.analyse(E, p, mask, rule=hid)
                if len(R):
                    # only series that co-elute with the class in the other form for half of their compositions can be found
                    R = R[R.profile_tested >= S.HALF_SHARE * R.compositions]
                    n["series"] += len(R)
                    for g in ("other_ion_form", "ion_of_named_class"):
                        n[g] += int(R[g].sum())
                    n["either"] += int((R.other_ion_form | R.ion_of_named_class).sum())
    out["series of a named class in one ion form"] = dict(n)
    log("series of a named class in one ion form", dict(n))
    # 3. unnamed nodes on the lattice around an unnamed node, within the tolerance of a pair: how many would be similar by accident at the limit of `unspecific`?
    where = np.array([k * CH2 + m * H2 for k in range(1, 5) for m in range(-3, 4)])
    e = []
    for p in (1, -1):
        k = np.sort(D.mz[D.unknown & (D.ion == p)])
        q = k[:: max(1, len(k) // 20000)]
        tol = S.pair_tolerance(q * 4e-6, q * 4e-6)
        e.append(sum(np.searchsorted(k, q + w * x + tol) - np.searchsorted(k, q + w * x - tol) for w in where for x in (1, -1)))
    e = np.concatenate(e)
    out["unnamed nodes on the lattice of a node"] = dict(quartiles=[float(x) for x in np.quantile(e, [0.25, 0.5, 0.75])], mean=round(float(e.mean()), 1), similar_by_accident_at_the_limit=round(float(e.mean() * A.UNSPECIFIC), 2))
    log(out["unnamed nodes on the lattice of a node"])
    named = np.flatnonzero((D.rule != "") & D.usable)
    named = named[:: max(1, len(named) // 40000)]
    v = D.alike(named)
    out["named lipid nodes that are unspecific"] = dict(nodes=len(v), too_few_random_nodes=int(np.isnan(v).sum()), share=round(float((v > A.UNSPECIFIC).mean()), 4))
    log(out["named lipid nodes that are unspecific"])
    return out


def non_lipid(D, log):
    lab = D.label
    strict = (D.nodes.lib_tier == "strict").to_numpy()
    out, rates = [], {}
    for name, extra in (("other, strict match", (lab == "other") & strict), ("other, strict or broad match", lab == "other"), ("lipid of the library without a rule", (lab == "lipid") & (D.rule == ""))):
        extra = extra & D.usable
        act = D.unknown | extra
        tot = collections.Counter()
        found = {}
        for p in (1, -1):
            T0 = S.find(D.E[p], D.mz, D.ntol, act & (D.ion == p))
            q = T0.assign(o=extra[T0.node]).groupby("series").o.mean()
            tot["series before"] += int((q >= 0.5).sum())
            R, T, _ = A.analyse(D, p, act, only=extra, off=("known_non_lipid",))          # these names are hidden here
            if not len(R):
                continue
            q = T.assign(o=extra[T.node]).groupby("series").o.mean()
            k = R.loc[q.index[q >= 0.5]]
            tot["series after the spectrum tests"] += len(k)
            tot["series that pass"] += int(k.passes.sum())
            for g in S.SERIES_GATES:
                tot["fails " + g] += int(k[g].sum())
            k = R.copy()
            k["passes"] &= q.reindex(R.index).fillna(0) >= 0.5
            found[p] = (k, T)
            for s in k.index[k.passes]:
                nd = T.node[T.series == s]
                ont = D.nodes.lib_ontology.to_numpy()[nd]
                top = collections.Counter(x for x, e in zip(ont, extra[nd]) if e).most_common(1)
                out.append(dict(set=name, polarity=p, compositions=int(k.compositions[s]), studies=int(k.studies[s]), chain_evidence=bool(k.chain_evidence[s]), mz_min=round(float(k.mz_min[s]), 2), ontology=top[0][0] if top else ""))
        fam, _ = A.families(D, found)
        F = find.summarise(D, found, fam)[0] if fam else pd.DataFrame(columns=["band"])
        rates[name] = dict(nodes=int(extra.sum()), **tot, families=len(F), **{"families in band " + b: int((F.band == b).sum()) for b, _, _ in find.BANDS})
        log(name, rates[name])
    # what do library names say about series that pass? lipids without a rule against everything else, per rank band
    extra = (lab != "") & (D.rule == "") & D.usable
    found = {}
    for p in (1, -1):
        R, T, _ = A.analyse(D, p, D.unknown | extra, only=extra, off=("known_non_lipid",))
        if len(R):
            q = T.assign(o=extra[T.node]).groupby("series").o.mean()
            R["passes"] &= q.reindex(R.index).fillna(0) >= 0.5
            found[p] = (R, T)
    fam = A.families(D, found)[0] if found else {}
    F, M = find.summarise(D, found, fam)[:2] if fam else (pd.DataFrame(dict(band=[], chain_evidence=np.zeros(0, bool))), pd.DataFrame(dict(family=[], node=np.zeros(0, int))))
    m = M.drop_duplicates(["family", "node"]).assign(lab=lambda v: lab[v.node])
    m = m[m.lab != ""].groupby("family").lab.agg(lambda v: (v == "other").mean())
    F["other"] = m.reindex(F.index) >= 0.5
    # doubtful: the library calls it something else than a lipid, but its formula is unknown or that of a long-chain compound
    long, has = long_chain(D)
    m = M.drop_duplicates(["family", "node"]).assign(lab=lambda v: lab[v.node], long=lambda v: long[v.node], has=lambda v: has[v.node])
    m = m[(m.lab == "other") & m.has].groupby("family").long.mean()
    F["certain"] = F.other & (m.reindex(F.index) < 0.5)
    b = {}
    for x, _, _ in find.BANDS:
        k = F[F.band == x]
        b[x] = dict(named_families=len(k), other=int(k.other.sum()), other_with_chain_ions=int((k.other & k.chain_evidence).sum()), with_chain_ions=int(k.chain_evidence.sum()), false_share_non_lipid=round(float(k.other.mean()), 3) if len(k) else None)
    k = F[F.chain_evidence]
    b["with chain ions"], b["mass defect only"] = dict(named_families=len(k), other=int(k.other.sum())), dict(named_families=int((~F.chain_evidence).sum()), other=int((F.other & ~F.chain_evidence).sum()))
    rates["bands"] = b
    rates["pooled"] = {n: dict(named=len(k), other=int(k.other.sum()), certain=int(k.certain.sum()), doubtful=int((k.other & ~k.certain).sum())) for n, k in (("all", F), ("with chain ions", F[F.chain_evidence]))}
    return pd.DataFrame(out), rates


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--what", required=True, choices=["limits", "chance", "hidden", "non-lipid", "background", "gates"])
    q.add_argument("--spacings", help="other wrong spacings, Da from CH2, separated by commas (written to chance-other.*)")
    a = q.parse_args()
    os.makedirs(a.to, exist_ok=True)
    f = lambda x: os.path.join(a.to, x)  # noqa: E731
    t0 = time.time()

    def log(*x):
        print("[%5.0f s]" % (time.time() - t0), *x, flush=True)
    D = A.Data(a.out)
    log("read")
    if a.what in ("limits", "background"):
        r = {"limits": limits, "background": background}[a.what](D, log)
        write_json(r, f(a.what + ".json"), indent=1)
        print(json.dumps(r, indent=1))
    if a.what == "chance":
        T, j = chance(D, log, [float(x) for x in a.spacings.split(",")] if a.spacings else WRONG)
        name = "chance-other" if a.spacings else "chance"
        T.round(4).to_csv(f(name + ".tsv"), sep="\t", index=False)
        write_json(j, f(name + ".json"), indent=1)
        print(T.round(3).to_string(index=False))
        print(json.dumps(j["bands"], indent=1))
    if a.what == "hidden":
        H = hidden(D, log)
        H.round(4).to_csv(f("hidden.tsv"), sep="\t", index=False)
        for name, h in (("all classes", H), ("without TG", H[H.group != "TG"]), ("classes with >= 20 species", H[H.species >= 20]), ("without TG, >= 20 species", H[(H.group != "TG") & (H.species >= 20)])):
            print(name, "class and polarity", len(h), "found", int(h.found.sum()), "= %.3f" % h.found.mean(), "| nodes", int(h.nodes.sum()), "in passing series", int(h.nodes_in_passing.sum()), "= %.3f" % (h.nodes_in_passing.sum() / h.nodes.sum()),
                  "| series per found class: median %.0f" % h.series_pass[h.found].median(), "max", int(h.series_pass.max()), "| members of the hidden group %.3f" % np.average(h.group_share[h.found], weights=h.nodes_in_passing[h.found]))
    if a.what == "non-lipid":
        T, r = non_lipid(D, log)
        T.to_csv(f("non_lipid.tsv"), sep="\t", index=False)
        write_json(r, f("non_lipid.json"), indent=1)
        print(json.dumps(r, indent=1))
    if a.what == "gates":
        base, out = None, []
        for g in [""] + S.NODE_GATES + S.SERIES_GATES:
            found, F = rows_of(D, D.unknown, off=(g,) if g else ())
            n = {p: int(v[0].passes.sum()) for p, v in found.items()}
            out.append(dict(test_off=g or "none", positive=n[1], negative=n[-1], families=len(F)))
            base = base or out[-1]
            out[-1]["families_more"] = out[-1]["families"] - base["families"]
            log(out[-1])
        pd.DataFrame(out).to_csv(f("gates_off.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
