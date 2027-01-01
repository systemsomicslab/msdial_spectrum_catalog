"""Reads the node table (one row per distinct MS/MS) and the tables that go with it.

A folder holds
  nodes.parquet    ion (1 or -1), mz (precursor); optional known, lipid, unknown (true or false), adduct (text, empty: not known)
  node_raw.npz     off, mz, it: uncleaned peaks of all nodes one after another, peaks of node i at off[i] to off[i + 1]
  node_runs.npz    ptr, run, rt: runs of each node and the retention time (minutes) in each; only for mark_coeluting.py
  spec.parquet     node, adduct, name, tier, fit of the single spectra; only for --adduct when nodes.parquet has no column adduct
Instead of a folder one table file with ion, mz, peaks_mz and peaks_it (lists) will do for the search.

known: the node has an annotation that you trust. lipid: this annotation is a lipid. unknown: the node has no name at all.
Tables of tools/lipid_series name these facts in their own columns (rule_class, lib_tier, ...); they are read from there."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from neighbour_rule import adduct_text, node_adducts

POLARITY = {"pos": 1, "neg": -1}


def _of_lipid_series(n):
    """Which nodes a lipid rule names without a misfit, and which a strict library match with a fitting mass."""
    return ((n.rule_class != "") & (n.rule_misfit == 0)).to_numpy(bool), ((n.lib_tier == "strict") & (n.lib_fit == "yes")).to_numpy(bool)


def facts(n):
    """Table with ion, mz, known, lipid, unknown from the columns of a node table."""
    q = pd.DataFrame(dict(ion=n.ion.to_numpy(), mz=n.mz.to_numpy(float)))
    if "known" not in n and "rule_class" in n:
        by_rule, by_library = _of_lipid_series(n)
        q["known"], q["lipid"], q["unknown"] = by_rule | by_library, by_rule, ((n.rule_class == "") & (n.lib_name == "")).to_numpy(bool)
        return q
    for c in ("known", "lipid"):
        q[c] = n[c].to_numpy(bool) if c in n else False
    q["unknown"] = n.unknown.to_numpy(bool) if "unknown" in n else ~q.known
    return q


def read_nodes(path):
    """-> table of facts, off, m/z, intensity."""
    if os.path.isdir(path):
        n = pd.read_parquet(os.path.join(path, "nodes.parquet"))
        with np.load(os.path.join(path, "node_raw.npz")) as z:
            off, mz, it = z["off"].astype(np.int64), z["mz"].astype(np.float32), z["it"].astype(np.float32)
    else:
        n = pd.read_parquet(path)
        off = np.r_[0, np.cumsum(n.peaks_mz.map(len).to_numpy())].astype(np.int64)
        mz, it = (np.concatenate([np.asarray(x, np.float32) for x in n[c]] or [np.empty(0, np.float32)]) for c in ("peaks_mz", "peaks_it"))
    if len(off) != len(n) + 1 or off[-1] != len(mz) or len(mz) != len(it):
        raise ValueError("the peaks do not fit the node table")
    return facts(n), off, mz, it


def read_adducts(path):
    """The known adduct of every node, '' where it is not known (neighbour_rule.node_adducts)."""
    n = pd.read_parquet(os.path.join(path, "nodes.parquet") if os.path.isdir(path) else path)
    if "adduct" in n:
        return adduct_text(n.adduct.fillna(""))
    f = os.path.join(path, "spec.parquet")
    if not os.path.isdir(path) or not os.path.exists(f):
        raise SystemExit("--adduct needs a column adduct in the node table, or spec.parquet beside it")
    s = pd.read_parquet(f, columns=["node", "adduct", "name", "tier", "fit"])
    return adducts_of_spectra(n, s[s.node >= 0])


def adducts_of_spectra(n, s):
    i, tier, name, fits = s.node.to_numpy(np.int64), s.tier.astype(str), s.name.astype(str), (s.fit == "yes").to_numpy()
    by_rule, by_library = _of_lipid_series(n)
    trusted = fits & (((tier == "rule").to_numpy() & by_rule[i]) | ((tier == "strict").to_numpy() & by_library[i]))
    return node_adducts(n.ion.to_numpy(), by_rule | by_library, i, s.adduct, trusted, ((name != "") | (tier != "")).to_numpy())


def one_polarity(q, off, mz, it, ion):
    """Nodes of one polarity by ascending precursor -> node numbers, their facts, off, m/z, intensity."""
    k = np.flatnonzero(q.ion.to_numpy() == ion)
    k = k[np.argsort(q.mz.to_numpy()[k], kind="stable")]
    n = np.diff(off)[k]
    start = np.r_[0, np.cumsum(n)].astype(np.int64)
    take = np.repeat(off[k] - start[:-1], n) + np.arange(start[-1])
    return k, q.iloc[k].reset_index(drop=True), start, mz[take], it[take]
