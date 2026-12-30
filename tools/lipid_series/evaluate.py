"""Step 5. Tests that can fail.

  evaluate.py --out FOLDER --to RESULT_FOLDER --what chance|hidden|non-lipid|gates

chance     the same search with wrong spacings instead of CH2. The spacings lie >= 2.5 mDa from CH2 exchanged for N, for O (with H2) and for 13C, and from
           O for NH2; exchanges of S or of two atoms can come closer (1.3 to 2.3 mDa), which makes the chance level too high, not too low. Per polarity, maker, size and rank band; also co-elution joins at displaced masses.
hidden     every lipid class of MS-DIAL is hidden in turn together with its relatives (same head group: acyl, O-, P-, any hydroxyl number); is its series found again?
non-lipid  nodes that measured library spectra name as something else than a lipid (mass fits) are treated as unknown: how many of their series pass?
gates      every test switched off in turn"""
from __future__ import annotations

import argparse
import collections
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
import series as S  # noqa: E402

WRONG = [0.0090, 0.0155, 0.0200, 0.0265, 0.0315, 0.0390, -0.0090, -0.0155, -0.0200, -0.0265, -0.0315, -0.0390]
SIZES = [("4", 4, 4), ("5", 5, 5), ("6-7", 6, 7), ("8-10", 8, 10), ("11-20", 11, 20), (">20", 21, 10 ** 6)]


def relatives(c):
    return re.sub(r" (?:[OP]-|;O\d+)", "", c)


def split(R, column):
    return R[column].value_counts().to_dict() if len(R) else {}


def size_of(R):
    return pd.Series(np.select([(R.compositions >= a) & (R.compositions <= b) for _, a, b in SIZES], [x for x, _, _ in SIZES], ""), index=R.index)


def rows_of(D, active, delta=0.0, **k):
    found = {p: A.analyse(D, p, active, delta, **k)[:2] for p in (1, -1)}
    fam, _ = A.families(D, {p: v for p, v in found.items() if len(v[0])}) if any(len(v[0]) for v in found.values()) else ({}, [])
    s = find.summarise(D, {p: v for p, v in found.items() if len(v[0])}, fam) if fam else None
    return found, (s[0] if s is not None and len(s) else pd.DataFrame(columns=["band", "points", "studies"]))


def chance(D, log, wrong=WRONG):
    table, bands = [], []
    for d in [0.0] + wrong:
        found, F = rows_of(D, D.unknown, d)
        for p, (R, _) in found.items():
            pol = "positive" if p > 0 else "negative"
            k = R[R.passes] if len(R) else pd.DataFrame(columns=["maker", "compositions", "chain_evidence", "studies", "dia_share"])
            for what, v in (("all", {"all": len(k)}), ("before the tests of a series", {"all": len(R)}), ("maker", split(k, "maker")), ("compositions", size_of(k).value_counts().to_dict() if len(k) else {}),
                            ("chain ions", split(k, "chain_evidence")), ("studies", {">=2": int((k.studies >= 2).sum()), "1": int((k.studies < 2).sum())}),
                            ("acquisition", {"DIA": int((k.dia_share >= 0.5).sum()), "DDA": int((k.dia_share < 0.5).sum())})):
                table += [dict(spacing=d, polarity=pol, by=what, group=str(g), series=int(n)) for g, n in v.items()]
        bands.append(dict(spacing=d, families=len(F), **{b: int((F.band == b).sum()) for b, _, _ in find.BANDS}))
        log("spacing CH2 %+.4f" % d, "families", len(F), {b: bands[-1][b] for b, _, _ in find.BANDS})
    T = pd.DataFrame(table)
    g = T.assign(kind=np.where(T.spacing == 0, "true", "wrong")).groupby(["by", "group", "polarity", "kind"]).series.sum().unstack(fill_value=0)
    g["wrong"] = g.wrong / len(wrong)
    w = T[T.spacing != 0].groupby(["by", "group", "polarity", "spacing"]).series.sum().unstack(fill_value=0).reindex(columns=wrong, fill_value=0)
    g["wrong_max"] = w.max(axis=1).reindex(g.index).fillna(0)
    g["share"] = g.wrong / g["true"]
    B = pd.DataFrame(bands).set_index("spacing")
    b = {x: dict(families=int(B.loc[0.0, x]), wrong_mean=float(B.drop(0.0)[x].mean()), wrong_max=int(B.drop(0.0)[x].max()), false_share_spacing=round(float(B.drop(0.0)[x].mean() / max(1, B.loc[0.0, x])), 4)) for x, _, _ in find.BANDS}
    # joins between ions of one compound: at displaced masses and displaced retention times
    found = {p: A.analyse(D, p, D.unknown)[:2] for p in (1, -1)}
    j = {}
    for name, k in (("true", {}), ("mass + 0.0113", dict(mass_shift=0.0113)), ("mass - 0.0113", dict(mass_shift=-0.0113)), ("mass + 0.0205", dict(mass_shift=0.0205)), ("time + 0.4 min", dict(rt_shift=0.4)), ("time - 0.4 min", dict(rt_shift=-0.4))):
        fam, joins = A.families(D, found, **k)
        j[name] = dict(families=len(set(fam.values())), **{w: len({x[:2] for x in joins if x[2] == w}) for w in ("ion form", "fragment", "polarity", "same lattice")})
        log("joins", name, j[name])
    # co-elution with known compounds: chance level of other_ion_form and in_source
    c = {}
    for name, t in (("true", 0.0), ("time + 0.4 min", 0.4), ("time - 0.4 min", -0.4)):
        r = [A.analyse(D, p, D.unknown, rt_shift=t)[0] for p in (1, -1)]
        c[name] = {g: int(sum(x[g].sum() for x in r)) for g in ("other_ion_form", "in_source")}
    log("co-elution with known compounds", c)
    return g.reset_index(), dict(bands=b, joins=j, coelution=c, spacings=wrong)


def hidden(D, log):
    rule, out = D.rule, []
    named = np.char.startswith(rule.astype(str), "named")
    groups = collections.defaultdict(set)
    for c in np.unique(rule[(rule != "") & ~named].astype(str)):
        groups[relatives(c)].add(c)
    sp = D.nodes.rule_species.to_numpy(dtype=object)
    for g, classes in sorted(groups.items()):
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
    fam, _ = A.families(D, found)
    F, M, _, _ = find.summarise(D, found, fam)
    m = M.drop_duplicates(["family", "node"]).assign(lab=lambda v: lab[v.node])
    m = m[m.lab != ""].groupby("family").lab.agg(lambda v: (v == "other").mean())
    F["other"] = m.reindex(F.index) >= 0.5
    b = {}
    for x, _, _ in find.BANDS:
        k = F[F.band == x]
        b[x] = dict(named_families=len(k), other=int(k.other.sum()), other_with_chain_ions=int((k.other & k.chain_evidence).sum()), with_chain_ions=int(k.chain_evidence.sum()), false_share_non_lipid=round(float(k.other.mean()), 3) if len(k) else None)
    k = F[F.chain_evidence]
    b["with chain ions"], b["mass defect only"] = dict(named_families=len(k), other=int(k.other.sum())), dict(named_families=int((~F.chain_evidence).sum()), other=int((F.other & ~F.chain_evidence).sum()))
    rates["bands"] = b
    return pd.DataFrame(out), rates


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--what", required=True, choices=["chance", "hidden", "non-lipid", "gates"])
    q.add_argument("--spacings", help="other wrong spacings, Da from CH2, separated by commas (written to chance-other.*)")
    a = q.parse_args()
    os.makedirs(a.to, exist_ok=True)
    f = lambda x: os.path.join(a.to, x)  # noqa: E731
    t0 = time.time()

    def log(*x):
        print("[%5.0f s]" % (time.time() - t0), *x, flush=True)
    D = A.Data(a.out)
    log("read")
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
