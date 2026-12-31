"""Reads the tables of tools/lipid_series and tools/ms2_neighbours for a list of families. Nothing is written.

One row per representative MS/MS of a member, with its peaks, its run and its study. Everything that a pack needs is computed later from these rows, so a pack can be
made again from the rows of some studies only."""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

from . import evidence, limits as L
from .files import read_json
from .licences import licence_class

BLANK_FILE = 2          # file kind in the npz files of the runs, see tools/lipid_series/extract.py
# library compounds that count as lipids: copied from tools/lipid_series/analysis.py (pull request 26)
LIPID = re.compile(r"fatty|acyl|glycer|phosphati|phosphosph|phosphochol|phosphoethanolamine|sphing|ceramid|steroid|sterol|cholest|ergost|stigmast|bile a|terpen|prostag|eicos|leukotr|thrombox|octadec|lineolic|"
                   r"carnitin|wax |saccharolip|vitamin d|retin|tocopher|triacyl|diacyl|n-acyl|androgen|estrogen|mineralocort|cardenol|bufanol|hopan|chain hydroxy acids|chain keto acids|glycolipid|withanol|limonoid|"
                   r"quinone and hydroquinone lipids|saponin|kaurane|germacran|iridoid|jasmonic|gibberell|abscisic|colensane|eudesm|cucurbit|furanoid|epoxy fatty|lipid", re.I)
SAMPLE = ("organ", "cell_type", "sample_role")
SPEC = ["run", "aid", "mz", "iso1", "iso2", "adduct", "name", "ontology", "tier", "fit", "dia", "node", "f_above", "f_half_ms2", "f_half_ms1", "f_blank_ratio"]


class Families:
    """rows: one per MS/MS of a member. pairs: neighbours of rule B with a name, one row per pair. table: one row per family (rank and so on), may be empty.
    studies: {accession: dict(repository, licence_text, licence)}, also for the studies of the neighbours."""

    def __init__(self, rows, pairs=None, table=None, studies=None):
        self.rows = rows.reset_index(drop=True)
        self.pairs = pairs if pairs is not None else pd.DataFrame(columns=["node", "cls", "name", "kind", "cosine", "matched", "adduct", "study_a", "study_b", "naming"])
        self.table = table if table is not None else pd.DataFrame()
        self.studies = studies or {s: dict(repository=a, licence_text=b, licence=c) for s, a, b, c in zip(rows.study, rows.repository, rows.licence_text, rows.licence)}

    @property
    def families(self):
        return list(dict.fromkeys(self.rows.family))


def _energy(folder_file, wanted):
    """{(unit key, alignment id): text} from the table of tools/ws8_l3si (unit_key, alignment_id, ce, ce_unit, ce_note)."""
    out = {}
    for t in pd.read_csv(folder_file, sep="\t", dtype=str, usecols=["unit_key", "alignment_id", "ce", "ce_unit", "ce_note"], chunksize=500_000, keep_default_na=False):
        t = t[t.unit_key.isin(wanted)]
        for u, a, e, unit, note in t.itertuples(index=False):
            if e:
                out[(u, int(a))] = " ".join(x for x in (e, unit, f"({note})" if note else "") if x)
    return out


def load(data, members, table=None, energies=None, pairs=None, log=print, run_errors=None):
    """data: folder of tools/lipid_series (nodes.parquet, spec.parquet, runs2.parquet, context.json, runs/). members: table with the columns of family_members.tsv
    (family, polarity, series, node, c, u, alignment_id, rt, study, unit_key). pairs: folder of tools/ms2_neighbours with the column adduct. energies: list of tables.
    run_errors: table of run_errors.py (unit_key, ppm, spread): the measured error of the MS/MS masses of a run."""
    f = lambda x: os.path.join(data, x)  # noqa: E731
    runs = pd.read_parquet(f("runs2.parquet"))
    context = read_json(f("context.json"))          # {unit key: dict(accession, licence, species, other, chromatography)}
    r = members.merge(runs[["unit_key", "run", "repository", "instrument", "maker", "cls", "shift"]], on="unit_key", validate="many_to_one")
    spec = pd.read_parquet(f("spec.parquet"), columns=SPEC)
    log("tables read,", len(r), "rows of members")
    nodes_of_interest = set(r.node)
    s = spec[spec.node.isin(nodes_of_interest)].copy()
    for c in ("adduct", "name", "ontology", "tier", "fit"):
        s[c] = s[c].astype(str)
    r = r.merge(s.rename(columns={"aid": "alignment_id", "mz": "mz_raw"}), on=["run", "alignment_id", "node"], how="left", validate="many_to_one")
    if r.mz_raw.isna().any():
        raise ValueError("members that are not in spec.parquet: %d" % r.mz_raw.isna().sum())
    r = r.rename(columns=dict(f_blank_ratio="blank_ratio"))
    z = r.adduct.str.contains(r"\]\d+[+-]$")
    r["multiple_charge"] = z | (r.f_above >= 0.05) | (r.f_half_ms2 >= 0.1) | (r.f_half_ms1 > 0)
    r["unnamed"] = (r.name == "") & (r.tier == "")
    r["shift"] = r["shift"].fillna(0.0)
    r["maker"], r["instrument"] = r.maker.fillna(""), r.instrument.fillna("")
    ctx = r.unit_key.map(context)
    r["licence_text"] = [c["licence"] or "" for c in ctx]
    r["licence"] = [licence_class(a, b) for a, b in zip(r.repository, r.licence_text)]
    r["organisms"] = [list(c["species"]) for c in ctx]
    r["sample_types"] = [[w for k in SAMPLE for w in c["other"].get(k, [])] for c in ctx]
    r["chromatography"] = [c["chromatography"] or "not stated" for c in ctx]
    r["hilic"] = r.chromatography.str.contains("hilic", case=False)
    energy = {}
    for t in energies or []:
        energy.update(_energy(t, set(r.unit_key)))
    r["energy"] = [energy.get(k, "") for k in zip(r.unit_key, r.alignment_id)]
    t = run_errors.set_index("unit_key") if run_errors is not None else pd.DataFrame(columns=["ppm", "spread"], dtype=float)
    r["run_ppm"], r["run_spread"] = r.unit_key.map(t.ppm).astype(float), r.unit_key.map(t.spread).astype(float)
    _runs(r, f("runs"), log)
    p = _pairs(pairs, r, spec, f("nodes.parquet"), runs, log) if pairs else None
    text = [context[u]["licence"] or "" for u in runs.unit_key]
    studies = {s: dict(repository=a, licence_text=b, licence=licence_class(a, b)) for s, a, b in zip(runs.accession, runs.repository, text)}
    return Families(r, p, table, studies)


def _runs(r, folder, log):
    """Peaks of every row, its partner ions in its run, and whether it looks like the M+2 peak of another ion."""
    peaks, tested, hits, below = [None] * len(r), [False] * len(r), [set()] * len(r), [False] * len(r)
    for n, (unit, g) in enumerate(r.groupby("unit_key", sort=True), 1):
        t = pd.read_parquet(os.path.join(folder, unit + ".parquet"), columns=["aid", "mz", "rt", "npk"])
        with np.load(os.path.join(folder, unit + ".npz")) as z:
            pm, pi, kinds = z["pmz"].astype(float), z["pit"].astype(float), z["kinds"]
            H = np.nan_to_num(z["heights"][:, kinds != BLANK_FILE]).astype(float)
        off = np.r_[0, np.cumsum(t.npk.to_numpy())]
        at = pd.Series(np.arange(len(t)), index=t.aid)
        spots = dict(mz=t.mz.to_numpy(float), rt=np.nan_to_num(t.rt.to_numpy(float), nan=-99.0), heights=H)
        for polarity, q in g.groupby("polarity"):
            want = [dict(key=i, spot=int(at[a])) for i, a in zip(q.index, q.alignment_id)]
            for key, ok, hit in evidence.partners(want, spots, int(polarity), L.accuracy(q.cls.iloc[0])):
                tested[key], hits[key] = ok, hit
            for key, hit in evidence.two_below(want, spots, L.accuracy(q.cls.iloc[0])):
                below[key] = hit
        for i, a in zip(g.index, g.alignment_id):
            k = int(at[a])
            m, w = pm[off[k]:off[k + 1]], pi[off[k]:off[k + 1]]
            o = np.argsort(m, kind="stable")
            peaks[i] = (m[o], w[o])
        if n % 50 == 0:
            log(n, "runs")
    r["peaks"], r["partner_tested"], r["partner_hits"], r["two_below"] = peaks, tested, hits, below


def _pairs(folder, r, spec, nodes_file, runs, log):
    """Neighbours of rule B with a name: not co-eluting, both precursors from m/z 400, no two different known adducts."""
    member = set(r.node)
    e = []
    for x in ("pos", "neg"):
        t = pd.read_parquet(os.path.join(folder, f"n_edges_{x}.parquet"), columns=["node_a", "node_b", "cosine", "matched", "rule_B", "adduct", "coeluting"])
        t = t[t.rule_B.astype(bool) & ~t.coeluting.astype(bool) & (t.adduct.astype(str) != "different")]
        for a, b in (("node_a", "node_b"), ("node_b", "node_a")):
            q = t[t[a].isin(member)]
            e.append(pd.DataFrame(dict(node=q[a].to_numpy(), other=q[b].to_numpy(), cosine=q.cosine.to_numpy(float), matched=q.matched.to_numpy(int), adduct=q.adduct.astype(str).to_numpy())))
    e = pd.concat(e, ignore_index=True)
    n = pd.read_parquet(nodes_file, columns=["lead", "rule_class", "rule_species", "lib_name", "lib_fit", "lib_ontology"])
    lead = n["lead"].to_numpy()
    lead_run, lead_mz = spec.run.to_numpy()[lead], spec.mz.to_numpy()[lead]
    study = runs.set_index("run").accession
    e = e[(lead_mz[e.node] >= L.NEIGHBOUR_MZ) & (lead_mz[e.other] >= L.NEIGHBOUR_MZ)]
    rule, lib = n.rule_class.to_numpy(str)[e.other], (n.lib_name.to_numpy(str) != "")[e.other] & (n.lib_fit.to_numpy(str) == "yes")[e.other]
    e = e.assign(kind=np.where(rule != "", "lipid_rule", np.where(lib, "private_library", "")))
    e["cls"] = np.where(rule != "", rule, n.lib_ontology.to_numpy(str)[e.other])
    e["name"] = np.where(rule != "", n.rule_species.to_numpy(str)[e.other], n.lib_name.to_numpy(str)[e.other])
    e = e[e.kind != ""].reset_index(drop=True)
    e["lipid"] = (e.kind == "lipid_rule") | e.cls.str.contains(LIPID)
    e["cls"] = e.cls.where(e.cls != "", "not stated")
    e["study_a"], e["study_b"] = study.reindex(lead_run[e.node]).to_numpy(), study.reindex(lead_run[e.other]).to_numpy()
    k = spec[spec.node.isin(set(e.other))]
    k = k[(k.tier.astype(str) == "rule") & (k.fit.astype(str) == "yes")]
    naming = k.assign(study=study.reindex(k.run).to_numpy()).groupby("node").study.agg(lambda v: sorted(set(v)))
    e["naming"] = [naming.get(x, []) for x in e.other]
    log("pairs with a named neighbour", len(e))
    return e.drop(columns=["other"])


def study_table(runs, context):
    """The words that the public metadata hold for each study: what the guard compares a pack with. runs: runs2.parquet as a table."""
    out = {}
    for r in runs.itertuples():
        c = context[r.unit_key]
        x = out.setdefault(r.accession, dict(repository=r.repository, licence_text=c["licence"] or "", words=set()))
        new = [*c["species"], *(w for k in SAMPLE for w in c["other"].get(k, [])), c["chromatography"] or "not stated", r.maker, r.instrument]
        x["words"] |= {w for w in new if isinstance(w, str) and w}
    return out
