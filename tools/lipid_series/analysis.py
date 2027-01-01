"""All tests of all series of one polarity, and the joining of series that are the same compounds seen as other ions."""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

import kernels as K
import series as S
from edges import COS, MIN_MATCHED, TOL, UNIT_MASS
from files import read_json
from jit import njit, prange
from masses import CH2, ELECTRON, FORMS, H2, form_mass, lipid_class, read_adduct

LIPID = re.compile(r"fatty|acyl|glycer|phosphati|phosphosph|phosphochol|phosphoethanolamine|sphing|ceramid|steroid|sterol|cholest|ergost|stigmast|bile a|terpen|prostag|eicos|leukotr|thrombox|octadec|lineolic|"
                   r"carnitin|wax |saccharolip|vitamin d|retin|tocopher|triacyl|diacyl|n-acyl|androgen|estrogen|mineralocort|cardenol|bufanol|hopan|chain hydroxy acids|chain keto acids|glycolipid|withanol|limonoid|"
                   r"quinone and hydroquinone lipids|saponin|kaurane|germacran|iridoid|jasmonic|gibberell|abscisic|colensane|eudesm|cucurbit|furanoid|epoxy fatty|lipid", re.I)
MAIN = {1: ["H", "NH4", "Na", "K", "-HO"], -1: ["-H", "CHO2", "C2H3O2", "Cl"]}
STUDY_DRT = 0.1           # min, co-elution between two runs of one study
MIN_SHARED = 3            # compositions that must agree before two ions are called the same compounds
UNKNOWN_MIN_MZ = 200.0
POLYMER_LENGTH = 4
# unspecific MS/MS: share of random nodes, off the lattice and 10 to 60 Da away, that are as similar as the partners of a series must be
UNSPECIFIC, RANDOM_NODES, RANDOM_LEAST = 0.003, 4000, 1000
RANDOM_NEAR, RANDOM_FAR, OFF_LATTICE = 10.0, 60.0, 0.03


class Data:
    """Everything that the tests need, read once."""

    def __init__(self, folder):
        f = lambda x: os.path.join(folder, x)  # noqa: E731
        self.folder = folder
        n = self.nodes = pd.read_parquet(f("nodes.parquet"))
        self.runs = pd.read_parquet(f("runs2.parquet"))
        self.context = read_json(f("context.json"))
        self.orders = pd.read_csv(f("runs_order.tsv"), sep="\t").orders.to_numpy(bool)
        self.study = self.runs.accession.astype("category").cat.codes.to_numpy()
        self.shift = self.runs["shift"].fillna(0).to_numpy()
        self.mz, self.ion = n.mz.to_numpy(), n.ion.to_numpy()
        self.orbitrap = (n.cls == "Orbitrap").to_numpy()
        self.ntol = S.tolerance(self.mz, self.orbitrap)
        z = np.load(f("node_peaks.npz"))
        self.off, self.pm, self.pi = z["off"], z["mz"].astype(np.float64), z["it"]
        z = np.load(f("node_runs.npz"))
        self.ptr, self.nrun, self.nrt = z["ptr"], z["run"], z["rt"]
        s = pd.read_parquet(f("spec.parquet"), columns=["run", "aid", "node", "rt", "mz", "adduct", "tier", "fit", "name", "g_blank", "f_blank_ratio"])
        s["mzc"] = s.mz / (1 + self.shift[s.run] * 1e-6)
        self.lead_run = s.run.to_numpy()[n.lead.to_numpy()]
        self.lead_mz = s.mz.to_numpy()[n.lead.to_numpy()]
        self.factor = 1 + self.shift[self.lead_run] * 1e-6
        k = s.node >= 0
        o = np.flatnonzero(k)[np.lexsort((s.rt.to_numpy()[k], s.run.to_numpy()[k]))]
        self.allrun, self.allrt, self.allnode, self.allmz = s.run.to_numpy()[o], s.rt.to_numpy(float)[o], s.node.to_numpy()[o], s.mzc.to_numpy()[o]
        self.allptr = np.searchsorted(self.allrun, np.arange(len(self.runs) + 1))
        tier, fit, name = s.tier.astype(str).to_numpy()[o], s.fit.astype(str).to_numpy()[o], s.name.astype(str).to_numpy()[o]
        rule, lib = (tier == "rule") & (fit == "yes"), (tier == "strict") & (fit == "yes")
        self.known_row = np.flatnonzero(rule | lib)          # positions in the table that is sorted by run and retention time
        self.kclass = np.array([lipid_class(x) or "named" if r else "library" for x, r in zip(name[self.known_row], rule[self.known_row])], dtype=object)
        self.allspec = o          # row of spec.parquet, for the height profiles
        z = np.load(f("heights.npz"))
        self.hptr, self.h = z["ptr"], z["h"]
        ad = s.adduct.astype(str).to_numpy()[o][self.known_row]
        add = {a: read_adduct(a) for a in np.unique(ad)}
        self.kadd = np.array([add[a][1] if add[a] and add[a][0] == 1 and abs(add[a][2]) == 1 else np.nan for a in ad])
        self.kptr = np.searchsorted(self.allrun[self.known_row], np.arange(len(self.runs) + 1))
        r = s[s.node >= 0].sort_values(["node", "run", "rt"], kind="stable")
        self.rows = r[["run", "aid", "rt", "mzc"]].reset_index(drop=True)
        self.rspec = r.index.to_numpy()
        self.rptr = np.searchsorted(r.node.to_numpy(), np.arange(len(n) + 1))
        self.rule = n.rule_class.to_numpy(dtype=object)
        self.lib = n.lib_name.to_numpy(dtype=object)
        ok = (self.mz >= UNKNOWN_MIN_MZ) & ~n.trap.to_numpy(bool)
        self.usable = ok
        self.unknown = ok & (self.rule == "") & (self.lib == "") & (n.rule_misfit.to_numpy() == 0)
        self.hits = S.chain_hits(self.ion, self.lead_mz, self.off, self.pm, self.pi, self.shift[self.lead_run], self.orbitrap)
        self.E = {p: dict(np.load(f(f"edges_{'pos' if p > 0 else 'neg'}.npz"))) for p in (1, -1)}
        self.contaminants = S.read_contaminants()
        v = S.lipid_rmd(self.mz[(self.rule != "") & (self.mz < 1000)])
        self.rmd = np.percentile(v, [5, 99.5])          # the window of the lipids that a rule names
        self.label = label(n, self.rule, self.lib)
        self.flag = {g: n["g_" + g].to_numpy() >= 0.5 for g in S.NODE_GATES}
        self.blank_tested, self.blank_flag = n.blank_tested.to_numpy() > 0, n.g_blank.to_numpy() >= 0.5
        self.maker = n.maker.to_numpy(dtype=object)
        self.peptide = S.peptide_ions(self.ion, self.lead_mz, self.off, self.pm, self.pi, self.shift[self.lead_run], self.orbitrap)
        self.polymer_row = polymer(self.E, self.mz, self.ntol)
        self.polymer_ladder = S.ladder(self.off, self.pm, self.pi, np.array(sorted(UNIT_MASS.values())), 0.004, 0.05)
        self.polymer = (self.polymer_row >= POLYMER_LENGTH) | (self.polymer_ladder >= POLYMER_LENGTH)
        self.top = K.top_peaks(self.off, self.pm.astype(np.float32), self.pi)
        self._alike = np.full(len(n), -1.0)          # -1: not asked yet, nan: too few random nodes

    def alike(self, nodes):
        """Per node: share of random nodes that are as similar by accident (see UNSPECIFIC). A node keeps its value, whatever series it is in."""
        todo = np.unique(nodes[self._alike[nodes] == -1])
        for p in (1, -1):
            q = todo[self.ion[todo] == p]
            if len(q):
                pool = np.random.default_rng(5).permutation(np.flatnonzero(self.usable & (self.ion == p)))
                hit, seen = random_partners(q, pool, self.lead_mz, *self.top, off_lattice(), RANDOM_NODES, TOL, COS, MIN_MATCHED)
                self._alike[q] = np.where(seen >= RANDOM_LEAST, hit / np.maximum(1, seen), np.nan)
        return self._alike[nodes]


def off_lattice():
    """Table by mDa: precursor differences that count for random partners."""
    d = np.arange(int(RANDOM_FAR * 1000) + 1) / 1000 + 0.0005
    away = np.abs(d[:, None] - np.array([abs(n * CH2 + m * H2) for n in range(5) for m in range(-4, 5)])[None, :]).min(1)
    return (d > RANDOM_NEAR) & (d < RANDOM_FAR) & (away > OFF_LATTICE)


@njit(parallel=True, cache=True)
def random_partners(q, pool, P, M, W, N, allow, sample, tol, cos, matched):
    """Per node of q: the first `sample` nodes of the pool at an allowed precursor difference, and how many of them are similar."""
    hit, seen = np.zeros(len(q), np.int64), np.zeros(len(q), np.int64)
    for a in prange(len(q)):
        x = q[a]
        for y in pool:
            d = int(abs(P[y] - P[x]) * 1000)
            if d >= len(allow) or not allow[d]:
                continue
            s, m, _, _ = K.modified_cosine(P[x], M[x], W[x], N[x], P[y], M[y], W[y], N[y], tol)
            hit[a] += s >= cos and m >= matched
            seen[a] += 1
            if seen[a] == sample:
                break
    return hit, seen


def label(n, rule, lib):
    """Per node: '' without a name, 'lipid', or 'other' = the measured library spectrum of something else whose mass fits."""
    ont = n.lib_ontology.astype(str)
    lip = ont.str.contains(LIPID).to_numpy()
    out = np.full(len(n), "", dtype=object)
    k = (lib != "") & (n.lib_fit == "yes").to_numpy() & (ont != "").to_numpy()
    out[k & lip] = "lipid"
    out[k & ~lip] = "other"
    out[rule != ""] = "lipid"
    return out


def polymer(E, mz, ntol):
    """Per node: the longest row of ions that differ by one repeat unit and have similar MS/MS, over all units."""
    best = np.ones(len(mz), np.int64)
    for e in E.values():
        tol = S.pair_tolerance(ntol[e["i"]], ntol[e["j"]])
        for m in UNIT_MASS.values():
            k = np.flatnonzero(np.abs(e["d"] - m) <= tol)
            if len(k):
                i, j = e["i"][k], e["j"][k]
                o = np.argsort(mz[i], kind="stable")
                np.maximum(best, S.rows_of_units(len(mz), i[o], j[o], j[np.argsort(-mz[j], kind="stable")], i[np.argsort(-mz[j], kind="stable")]), out=best)
    return best


def share(T, bad, what=None):
    """Per series: share of the compositions of which at least half of the nodes are bad (among the nodes where `what`)."""
    t = T.assign(bad=bad[T.node.to_numpy()].astype(float), w=True if what is None else what[T.node.to_numpy()])
    g = t[t.w].groupby(["series", "c", "u"]).bad.mean().ge(0.5).groupby("series")
    return g.mean(), g.size()


def analyse(D, p, active, delta=0.0, strict=True, hide=(), off=(), only=None, rt_shift=0.0, min_compositions=S.MIN_COMPOSITIONS, rule=None):
    """Series of polarity p over the active nodes. Returns (table of the series with one column per test, members, counts of the first pass).

    hide: classes whose names are not known here (test with hidden classes). off: tests that are switched off. only: mask, series without such a node are skipped.
    rt_shift: minutes added to the members' retention time in the co-elution tests: their chance level."""
    E, rule = D.E[p], D.rule if rule is None else rule
    act = active & (D.ion == p)
    first = {}
    T = S.find(E, D.mz, D.ntol, act, delta, strict, min_compositions)
    if only is not None and len(T):
        T = T[T.groupby("series").node.transform(lambda v: only[v.to_numpy()].any()).astype(bool)]
    first["series before any test"] = T.series.nunique()
    gone = np.zeros(len(D.mz), bool)
    failed = {}
    for g in S.NODE_GATES:
        if g in off or not len(T):
            continue
        sh, _ = share(T, D.flag[g])
        bad = sh.index[sh >= S.HALF_SHARE]
        failed[g] = set(bad)
        gone[T.node[T.series.isin(bad)]] = True
        gone |= D.flag[g]
    for g, v in failed.items():
        first["fails " + g] = len(v)
        first["fails only " + g] = len(v - set().union(*[w for h, w in failed.items() if h != g]))
    if failed:
        T = S.find(E, D.mz, D.ntol, act & ~gone, delta, strict, min_compositions)
        if only is not None and len(T):
            T = T[T.groupby("series").node.transform(lambda v: only[v.to_numpy()].any()).astype(bool)]
    if not len(T):
        return pd.DataFrame(), T, first
    T = T.reset_index(drop=True)
    T["comp"] = T.groupby(["c", "u"]).ngroup()
    R = tests(D, p, T, rule, hide, rt_shift, delta)
    R["fails"] = [",".join(g for g in S.SERIES_GATES if g not in off and x[g]) for x in R[S.SERIES_GATES].to_dict("records")]
    R["passes"] = R.fails == ""
    first["series after the spectrum tests"] = len(R)
    for g in S.SERIES_GATES:
        first["fails " + g], first["fails only " + g] = int(R[g].sum()), int((R.fails == g).sum())
    first["series that pass"] = int(R.passes.sum())
    return R, T, first


def tests(D, p, T, rule, hide, rt_shift, delta):
    E, ns = D.E[p], T.groupby("series").comp.nunique()
    ser, comp = np.full(len(D.mz), -1), np.full(len(D.mz), -1)
    ser[T.node], comp[T.node] = T.series, T.comp
    n = D.nodes
    R = pd.DataFrame(dict(polarity=p, compositions=ns, nodes=T.groupby("series").size(), carbons=T.groupby("series").c.nunique(), carbon_span=T.groupby("series").c.agg(np.ptp),
                          unsaturation_span=T.groupby("series").u.agg(np.ptp), mz_min=T.assign(m=D.mz[T.node]).groupby("series").m.min(), mz_max=T.assign(m=D.mz[T.node]).groupby("series").m.max()))
    # rows of the members
    nd = T.node.to_numpy()
    c = D.rptr[nd + 1] - D.rptr[nd]
    own = np.repeat(np.arange(len(T)), c)
    at = np.repeat(D.rptr[nd] - np.r_[0, np.cumsum(c)[:-1]], c) + np.arange(c.sum())
    q = pd.DataFrame(dict(series=T.series.to_numpy()[own], comp=T.comp.to_numpy()[own], c=T.c.to_numpy()[own], u=T.u.to_numpy()[own], node=T.node.to_numpy()[own], run=D.rows.run.to_numpy()[at],
                          rt=D.rows.rt.to_numpy(float)[at] + rt_shift, mz=D.rows.mzc.to_numpy()[at], spec=D.rspec[at]))
    q["study"] = D.study[q.run]
    g = q.groupby("series")
    R["spectra"], R["runs"], R["studies"] = g.size(), g.run.nunique(), g.study.nunique()
    R["instrument_makers"] = q.assign(m=D.runs.maker.to_numpy()[q.run]).groupby("series").m.nunique()
    R["maker"] = T.assign(m=D.maker[T.node]).groupby("series").m.agg(lambda v: v.value_counts().sort_index(kind="stable").sort_values(ascending=False, kind="stable").index[0])
    R["dia_share"] = T.assign(m=n.dia.to_numpy()[T.node]).groupby("series").m.mean()
    R["dia_negative"] = (p == -1) & (R.dia_share >= 0.5)          # these series miss the 10 % chance level: marked, and left out of headline counts
    R["silico"] = T.assign(m=n.silico.to_numpy()[T.node] > 0).groupby("series").m.mean()

    # blank
    sh, k = share(T, D.blank_flag, D.blank_tested)
    R["blank_share"], R["blank_tested"] = sh, k
    R["blank_tested"] = R.blank_tested.fillna(0).astype(int)
    R["blank"] = R.blank_share.fillna(0) >= S.HALF_SHARE
    R["blank_ok"] = (R.blank_tested >= S.HALF_SHARE * ns) & ~R.blank

    # known class: same mass or homologous, similar MS/MS
    tol = S.pair_tolerance(D.ntol[E["i"]], D.ntol[E["j"]])
    L = (E["d"] <= tol) | S.pick(E, tol, 0.0, False)
    link = []
    for a, b in ((E["i"][L], E["j"][L]), (E["j"][L], E["i"][L])):
        k = (ser[a] >= 0) & (rule[b] != "")
        link.append(pd.DataFrame(dict(series=ser[a[k]], comp=comp[a[k]], cls=rule[b[k]])))
    link = pd.concat(link)
    R["linked_known"] = (link.groupby("series").comp.nunique() / ns).reindex(R.index).fillna(0.0)
    x = link.groupby(["series", "cls"]).comp.nunique().reset_index().sort_values(["series", "comp", "cls"], ascending=[True, False, True]).drop_duplicates("series").set_index("series")
    R["linked_class"], R["linked_class_share"] = x.cls, x.comp / ns
    R["known_class"] = R.linked_class_share.fillna(0) >= S.HALF_SHARE
    k = [(ser[a] >= 0) & (D.lib[b] != "") & (rule[b] == "") for a, b in ((E["i"][L], E["j"][L]), (E["j"][L], E["i"][L]))]
    x = pd.concat([pd.DataFrame(dict(series=ser[a[z]], comp=comp[a[z]])) for z, a in zip(k, (E["i"][L], E["j"][L]))])
    R["linked_library"] = (x.groupby("series").comp.nunique() / ns).reindex(R.index).fillna(0.0)
    x = pd.concat([pd.DataFrame(dict(series=ser[a[k]], comp=comp[a[k]], lab=D.label[b[k]])) for a, b in ((E["i"][L], E["j"][L]), (E["j"][L], E["i"][L])) for k in [(ser[a] >= 0) & (rule[b] == "") & (D.label[b] != "")]])
    x = x.groupby(["series", "lab"]).comp.nunique().unstack(fill_value=0).reindex(columns=["lipid", "other"], fill_value=0).div(ns, axis=0).reindex(R.index).fillna(0.0)
    R["linked_library_lipid"], R["linked_non_lipid"] = x.lipid, x.other
    R["known_non_lipid"] = (x.other >= S.HALF_SHARE) & (x.other > x.lipid)

    # repeat unit of a polymer: >= 4 ions, or >= 4 fragments, in a row, each one unit heavier than the last (one step is also what a hydroxyl group on a longer chain gives)
    R["polymer_share"] = share(T, D.polymer)[0]
    R["polymer_unit"] = R.polymer_share >= S.HALF_SHARE

    R["peptide_share"] = share(T, D.peptide >= 3)[0]          # three different amino acids: a peptide, not a lipid with one amino acid as head group
    R["peptide"] = R.peptide_share >= S.HALF_SHARE

    # order of retention over all pairs of members
    up, dn, runs_tested = order(q[D.orders[q.run]])
    R["order_pairs"], R["order_right"], R["order_runs"] = (up + dn).reindex(R.index).fillna(0).astype(int), (up / (up + dn)).reindex(R.index), runs_tested.reindex(R.index).fillna(0).astype(int)
    R["retention"] = (R.order_pairs >= 5) & (R.order_right < S.ORDER_SHARE)

    # co-elution with a known compound
    a, b = S.coeluting(q.run.to_numpy(), q.rt.to_numpy(), D.kptr, D.allrt[D.known_row])
    if len(hide):
        z = ~np.isin(D.kclass[b], list(hide))
        a, b = a[z], b[z]
    d = q.mz.to_numpy()[a] - D.allmz[D.known_row[b]] + D.kadd[b]            # mass added to the molecule if the member is another ion of it
    tl = S.pair_tolerance(D.ntol[q.node.to_numpy()[a]], 0)
    best = pd.Series(0, index=R.index)
    form_of = pd.Series("", index=R.index, dtype=object)
    for f in S.FORMS[p]:
        add = form_mass(f) - p * ELECTRON
        z = (np.abs(d - add) <= tl) & (np.abs(add - D.kadd[b]) > 0.02)
        if not z.any():
            continue
        x = pd.DataFrame(dict(series=q.series.to_numpy()[a[z]], comp=q.comp.to_numpy()[a[z]], cls=D.kclass[b[z]])).groupby(["series", "cls"]).comp.nunique().groupby("series").max().reindex(R.index).fillna(0).astype(int)
        form_of[x > best] = f
        best = np.maximum(best, x)
    R["ion_form_share"], R["ion_form"] = best / ns, form_of
    R["other_ion_form"] = (best >= MIN_SHARED) & (R.ion_form_share >= S.HALF_SHARE)

    # another ion of a named class, whatever the ion is: one mass difference and the same height profile over the files
    d = q.mz.to_numpy()[a] - D.allmz[D.known_row[b]]
    z = np.abs(d) > 0.01
    a, b, d = a[z], b[z], d[z]
    r = S.profile_r(q.spec.to_numpy()[a], D.allspec[D.known_row[b]], D.hptr, D.h)
    R["profile_tested"] = pd.Series(q.comp.to_numpy()[a[np.isfinite(r)]]).groupby(q.series.to_numpy()[a[np.isfinite(r)]]).nunique().reindex(R.index).fillna(0).astype(int)
    z = r >= S.PROFILE_R
    a, b, d, r = a[z], b[z], d[z], r[z]
    names, cl = np.unique(D.kclass[b].astype(str), return_inverse=True)
    x, rows = S.one_difference(q.series.to_numpy()[a] * (len(names) + 1) + cl, d, q.comp.to_numpy()[a])
    x["series"], x["cls"], x["r"] = x.index // (len(names) + 1), [names[i] for i in x.index % (len(names) + 1)], [float(np.median(r[v])) for v in rows]
    x = x.sort_values(["series", "n", "cls"], ascending=[True, False, True], kind="stable").drop_duplicates("series").set_index("series").reindex(R.index)
    n_same = x.n.fillna(0).astype(int)
    R["named_class_share"], R["named_class"], R["named_class_difference"], R["named_class_r"] = n_same / ns, x.cls, x.d, x.r
    R["ion_of_named_class"] = (n_same >= MIN_SHARED) & (R.named_class_share >= S.HALF_SHARE)

    # member seen as a fragment in the MS/MS of a heavier ion at the same time
    a, b = S.coeluting(q.run.to_numpy(), q.rt.to_numpy(), D.allptr, D.allrt)
    z = D.allmz[b] > q.mz.to_numpy()[a] + 10
    a, b = a[z], b[z]
    m, node = q.mz.to_numpy()[a], D.allnode[b]
    z = S._in_spectrum(node, m, D.factor[node], D.off, D.pm, D.pi, 0.005, 0.05)
    a, b, node = a[z], b[z], node[z]
    par = pd.DataFrame(dict(series=q.series.to_numpy()[a], comp=q.comp.to_numpy()[a], known=(rule[node] != "") | (D.lib[node] != ""), parent=ser[node]))
    R["fragment_of_known"] = (par[par.known].groupby("series").comp.nunique() / ns).reindex(R.index).fillna(0.0)
    R["fragment_of_any"] = (par.groupby("series").comp.nunique() / ns).reindex(R.index).fillna(0.0)
    R["in_source"] = (R.fragment_of_known >= S.HALF_SHARE) & (R.fragment_of_known * ns >= MIN_SHARED)

    # a few common fragments are like many other spectra: no evidence that the members belong together
    v = D.alike(T.node.to_numpy())
    R["alike_by_accident"] = T.assign(v=v).groupby("series").v.median()
    bad = np.zeros(len(D.mz), bool)
    bad[T.node[v > UNSPECIFIC]] = True
    R["unspecific_share"] = share(T, bad)[0]
    R["unspecific"] = R.unspecific_share >= S.HALF_SHARE

    single(D, p, T, R, ns)
    return R


def order(q):
    """Per series: pairs of compositions whose order of retention can be predicted, inside runs that order chains."""
    g = q.groupby(["series", "run", "c", "u"], sort=True).rt.median().reset_index()
    key = g.series.to_numpy() * 100_000 + g.run.to_numpy()
    cut = np.flatnonzero(np.diff(key)) + 1
    up, dn, nr = {}, {}, {}
    c, u, rt, ser = g.c.to_numpy(), g.u.to_numpy(), g.rt.to_numpy(), g.series.to_numpy()
    for a, b in zip(np.r_[0, cut], np.r_[cut, len(g)]):
        if b - a < 2:
            continue
        dc, du, dr = c[a:b][:, None] - c[a:b][None], u[a:b][:, None] - u[a:b][None], rt[a:b][:, None] - rt[a:b][None]
        k = ((dc > 0) & ((du >= 0) | (dc > -2 * du))) | ((dc == 0) & (du > 0))
        s = ser[a]
        up[s] = up.get(s, 0) + int((k & (dr > 0.02)).sum())
        dn[s] = dn.get(s, 0) + int((k & (dr < -0.02)).sum())
        nr[s] = nr.get(s, 0) + 1
    return pd.Series(up, dtype=float), pd.Series(dn, dtype=float), pd.Series(nr, dtype=float)


def single(D, p, T, R, ns):
    """Tests that look at the spectra of one series: contaminants, chain ions, shared ions, mass defect. One node per composition: most spectra, then most fragments."""
    n = D.nodes
    size, npk = n["size"].to_numpy(), n.npk.to_numpy()
    out = []
    table = [x for x in D.contaminants if x["polarity"] == p]
    trivial = np.array(list(S.TRIVIAL_LOSS.values()))
    for s, g in T.groupby("series"):
        nd = g.node.to_numpy()
        o = np.lexsort((nd, -npk[nd], -size[nd], g.comp.to_numpy()))
        rep = nd[o][np.r_[True, np.diff(g.comp.to_numpy()[o]) != 0]]
        k = len(rep)
        need = max(3, int(np.ceil(0.6 * k)))
        pk = [(D.pm[D.off[x]:D.off[x + 1]] / D.factor[x], D.pi[D.off[x]:D.off[x + 1]] / D.pi[D.off[x]:D.off[x + 1]].max()) for x in rep]
        m = D.mz[rep]
        V, W, Q = np.concatenate([x[0] for x in pk]), np.concatenate([x[1] for x in pk]), np.repeat(np.arange(k), [len(x[0]) for x in pk])
        z = W >= 0.03
        ions = S.constant(V[z], Q[z], W[z], need)
        losses = [x for x in S.constant((m[Q] - V)[z], Q[z], W[z], need) if x[0] > 5]
        h = D.hits[:, rep]
        chain = (h.max(2) >= 0.05).mean(1)                       # decoy 0 = true masses
        r = dict(series=s, shared_ions=len(ions), shared_losses=len([x for x in losses if np.abs(trivial - x[0]).min() > 0.006]), chain_share=chain[0], chain_decoy=chain[1:].mean(), chain_decoy_max=chain[1:].max(),
                 rmd=float(np.median(S.lipid_rmd(m))))
        # contaminants: the masses of a class in one ion form, and an ion or loss of that class in the MS/MS
        tol = np.maximum(0.003, S.pair_tolerance(D.ntol[rep], 0))
        r["contaminant_class"], r["contaminant_mass"], r["contaminant_share"] = "", 0.0, 0.0
        for x in table:
            q = np.clip(np.searchsorted(x["mz"], m), 1, max(1, len(x["mz"]) - 1)) if len(x["mz"]) > 1 else np.zeros(k, int)
            e = np.abs(x["mz"][q] - m)
            if len(x["mz"]) > 1:
                e = np.minimum(e, np.abs(x["mz"][q - 1] - m))
            fit = e <= tol
            if fit.mean() < S.HALF_SHARE or fit.sum() < MIN_SHARED:
                continue
            seen = np.array([f and any(S.evidence_hit(v, p, m[i], pk[i][0], pk[i][1], 0.005) for v in x["evidence"] if v != "u") for i, f in enumerate(fit)])
            if (seen.mean(), fit.mean()) > (r["contaminant_share"], r["contaminant_mass"]):
                r["contaminant_class"], r["contaminant_mass"], r["contaminant_share"] = x["name"] + " / " + x["form"], fit.mean(), seen.mean()
        r["contaminant"] = r["contaminant_share"] >= S.HALF_SHARE
        out.append(r)
    out = pd.DataFrame(out).set_index("series")
    for c in out.columns:
        R[c] = out[c]
    hits, dec = R.chain_share * ns, (R.chain_decoy * ns * 6 + 0.5) / (6 * ns + 1)
    from scipy.stats import binom
    R["chain_p"] = binom.sf(np.rint(hits) - 1, ns, dec)
    R["chain_evidence"] = (R.chain_share >= S.HALF_SHARE) & (R.chain_share > R.chain_decoy_max) & (R.chain_p <= 0.01)
    R["mass_defect"] = (R.rmd >= D.rmd[0]) & (R.rmd <= D.rmd[1])
    R["lipid_evidence"] = ~(R.chain_evidence | R.mass_defect)          # True = the series FAILS this test


# ------------------------------------------------------------------ families
def families(D, found, drt=S.DRT, study_drt=STUDY_DRT, mass_shift=0.0, rt_shift=0.0):
    """Join series that are the same compounds as other ions. found: {polarity: (table, members)}; only series that pass are joined.
    Returns the family of each (polarity, series) and the list of joins with their reason."""
    M = []
    for p, (R, T) in found.items():
        t = T[T.series.isin(R.index[R.passes])]
        for s, x, c, u in zip(t.series, t.node, t.c, t.u):
            a, b = D.rptr[x], D.rptr[x + 1]
            M.append(pd.DataFrame(dict(p=p, series=s, node=x, c=c, u=u, run=D.rows.run.to_numpy()[a:b], rt=D.rows.rt.to_numpy(float)[a:b], mz=D.rows.mzc.to_numpy()[a:b], spec=D.rspec[a:b])))
    key = {}
    for p, (R, T) in found.items():
        for s in R.index[R.passes]:
            key[(p, s)] = len(key)
    joins = []
    if not M:
        return {}, joins
    M = pd.concat(M, ignore_index=True)
    M["id"] = [key[x] for x in zip(M.p, M.series)]
    M["comp"] = (M.c - M.c.min()) * 1000 + M.u - M.u.min()
    M["study"] = D.study[M.run]
    size = M.groupby("id").comp.nunique().to_numpy()

    def close(col, tol, other=None):
        t = M.sort_values([col, "rt"], kind="stable")
        ptr = np.searchsorted(t[col].to_numpy(), np.arange(max(len(D.runs), int(D.study.max()) + 1) + 1))
        a, b = S.coeluting(M[col].to_numpy(), M.rt.to_numpy() + rt_shift, ptr, t.rt.to_numpy(), tol)
        return a, t.index.to_numpy()[b]

    def count(a, b, d, targets, why, ok=None):
        i, j = M.id.to_numpy()[a], M.id.to_numpy()[b]
        tl = S.pair_tolerance(D.ntol[M.node.to_numpy()[a]], D.ntol[M.node.to_numpy()[b]])
        for t, name in targets:
            z = np.abs(d - t - mass_shift) <= tl
            if ok is not None:
                z &= ok
            if not z.any():
                continue
            x = pd.DataFrame(dict(i=i[z], j=j[z], a=M.comp.to_numpy()[a[z]], b=M.comp.to_numpy()[b[z]], o=(M.c.to_numpy()[a[z]] - M.c.to_numpy()[b[z]]) * 1000 + M.u.to_numpy()[a[z]] - M.u.to_numpy()[b[z]]))
            x = x.groupby(["i", "j", "o"]).a.nunique().reset_index()
            x = x[(x.a >= MIN_SHARED) & (x.a >= np.minimum(size[x.i], size[x.j]) / 3)]
            joins.extend((int(r.i), int(r.j), why, name, int(r.a)) for r in x.itertuples())
    # 1. other ion forms in one run
    a, b = close("run", drt)
    pa, d = M.p.to_numpy()[a], M.mz.to_numpy()[a] - M.mz.to_numpy()[b]
    z = (M.id.to_numpy()[a] != M.id.to_numpy()[b]) & (d > 0.01)
    a, b, d, pa = a[z], b[z], d[z], pa[z]
    everything = a, b, d
    z = d > 1.5
    a, b, d, pa = a[z], b[z], d[z], pa[z]
    for p in (1, -1):
        k = pa == p
        t = {}
        for x in FORMS[p]:
            for y in MAIN[p]:
                v = abs(form_mass(x) - form_mass(y))
                if v > 1.5:
                    t.setdefault(round(v, 4), f"{x} / {y}")
        count(a[k], b[k], d[k], sorted(t.items()), "ion form")
    # 2. the lighter one is a fragment of the heavier one
    nb, na = M.node.to_numpy()[a], M.node.to_numpy()[b]
    ok = S._in_spectrum(nb, D.mz[na] + mass_shift, D.factor[nb], D.off, D.pm, D.pi, 0.005, 0.05)
    x = pd.DataFrame(dict(i=M.id.to_numpy()[a][ok], j=M.id.to_numpy()[b][ok], a=M.comp.to_numpy()[b][ok]))
    x = x.groupby(["i", "j"]).a.nunique().reset_index()
    x = x[(x.a >= MIN_SHARED) & (x.a >= size[x.j] / 2)]
    joins.extend((int(r.i), int(r.j), "fragment", "", int(r.a)) for r in x.itertuples())
    # 3. any other ion of the same compounds: one mass difference and the same height profile over the files
    if mass_shift == 0:
        a, b, d = everything
        z = S.profile_r(M.spec.to_numpy()[a], M.spec.to_numpy()[b], D.hptr, D.h) >= S.PROFILE_R
        a, b, d = a[z], b[z], d[z]
        x, _ = S.one_difference(M.id.to_numpy()[a] * len(size) + M.id.to_numpy()[b], d, M.comp.to_numpy()[a])
        i, j = x.index.to_numpy(int) // len(size), x.index.to_numpy(int) % len(size)
        z = (x.n.to_numpy() >= MIN_SHARED) & (x.n.to_numpy() >= S.HALF_SHARE * np.minimum(size[i], size[j]))
        joins.extend((int(v), int(w), "companion", "%.4f" % e, int(n)) for v, w, e, n in zip(i[z], j[z], x.d.to_numpy()[z], x.n.to_numpy()[z]))
    # 4. the other polarity of the same study
    if len(found) == 2:
        a, b = close("study", study_drt)
        z = (M.p.to_numpy()[a] == 1) & (M.p.to_numpy()[b] == -1)
        a, b = a[z], b[z]
        t = [(form_mass(x) - ELECTRON - form_mass(y) - ELECTRON, f"{x} / {y}") for x in MAIN[1] for y in MAIN[-1]]
        count(a, b, M.mz.to_numpy()[a] - M.mz.to_numpy()[b], t, "polarity")
    # 5. pieces of one series: same lattice, similar MS/MS, but no common run
    for p, (R, T) in found.items():
        E = D.E[p]
        idn = np.full(len(D.mz), -1)
        t = T[T.series.isin(R.index[R.passes])]
        idn[t.node] = [key[(p, s)] for s in t.series]
        tol = S.pair_tolerance(D.ntol[E["i"]], D.ntol[E["j"]])
        k = ((E["d"] <= tol) | S.pick(E, tol, 0.0, False)) & (idn[E["i"]] >= 0) & (idn[E["j"]] >= 0) & (idn[E["i"]] != idn[E["j"]])
        if k.any() and mass_shift == 0 and rt_shift == 0:
            i, j = np.minimum(idn[E["i"][k]], idn[E["j"][k]]), np.maximum(idn[E["i"][k]], idn[E["j"][k]])
            x = pd.DataFrame(dict(i=i, j=j)).value_counts().reset_index(name="k")
            joins.extend((int(r.i), int(r.j), "same lattice", "", int(r.k)) for r in x.itertuples() if r.k >= MIN_SHARED)
    root = list(range(len(key)))

    def up(x):
        while root[x] != x:
            x = root[x]
        return x
    for i, j, *_ in joins:
        a, b = up(i), up(j)
        root[max(a, b)] = min(a, b)
    return {k: up(v) for k, v in key.items()}, joins
