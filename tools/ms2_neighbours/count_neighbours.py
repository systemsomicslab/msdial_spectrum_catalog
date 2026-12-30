"""Step 3. How many nodes have a neighbour, for each rule with and without the filters.

  count_neighbours.py --pairs OUT/n [--no-runs]          -> n_counts.tsv

Rows: conditions on the pair. filters: both precursors >= 400 Da and not co-eluting (with --no-runs, for tables without runs and retention
times, only the precursors are asked, and the rows say so). Pairs of equal precursor mass are left out.
Columns: nodes of the group; of them with any neighbour, with a neighbour that has a trusted annotation, with an annotated lipid as neighbour.
The use of rule B that docs/ms2_neighbours.md allows is the column with_lipid in the rows "B, filters, adduct same" and "... unknown"."""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from neighbour_rule import SMALLEST_PRECURSOR  # noqa: E402
from node_tables import POLARITY  # noqa: E402


def counts(d, t):
    """d, t: tables of find_neighbours.py -> one row per condition and group. Without the column coeluting in d the rows say so."""
    at = pd.Series(np.arange(len(t)), index=t.node)
    a, b, mz = at.loc[d.node_a].to_numpy(), at.loc[d.node_b].to_numpy(), t.mz.to_numpy()
    known, lipid, unknown = (t[c].to_numpy(bool) for c in ("known", "lipid", "unknown"))
    other = ~d.same_mass.to_numpy(bool)
    rule_b = other & d.rule_B.to_numpy(bool)
    filters = (mz[a] >= SMALLEST_PRECURSOR) & (mz[b] >= SMALLEST_PRECURSOR)
    f = "filters"
    if "coeluting" in d:
        filters &= ~d.coeluting.to_numpy(bool)
    else:
        f = "precursor filter only"
    conditions = {"A": other, f"A, {f}": other & filters, "B": rule_b, f"B, {f}": rule_b & filters}
    if "adduct" in d:
        state = d.adduct.to_numpy(str)
        for s in ("same", "unknown", "different"):
            conditions[f"B, {f}, adduct {s}"] = rule_b & filters & (state == s)
        conditions[f"B, {f}, adduct same or unknown"] = rule_b & filters & (state != "different")
    groups = {"all": np.ones(len(t), bool), "unknown": unknown, f"unknown, precursor >= {SMALLEST_PRECURSOR:.0f}": unknown & (mz >= SMALLEST_PRECURSOR), "trusted annotation": known}
    rows = []
    for c, k in conditions.items():
        x, y = np.r_[a[k], b[k]], np.r_[b[k], a[k]]
        any_, trusted, fat = (np.bincount(x[m[y]], minlength=len(t)) > 0 for m in (np.ones(len(t), bool), known, lipid))
        for g, m in groups.items():
            rows.append(dict(condition=c, group=g, pairs=int(k.sum()), nodes=int(m.sum()), with_neighbour=int((any_ & m).sum()), with_trusted=int((trusted & m).sum()), with_lipid=int((fat & m).sum())))
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pairs", required=True)
    p.add_argument("--no-runs", action="store_true", help="co-elution cannot be checked")
    a = p.parse_args()
    out = []
    for name in POLARITY:
        if os.path.exists(f"{a.pairs}_pairs_{name}.parquet"):
            d, t = (pd.read_parquet(f"{a.pairs}_{x}_{name}.parquet") for x in ("pairs", "nodes"))
            if "coeluting" not in d and not a.no_runs:
                raise SystemExit("run mark_coeluting.py first, or say --no-runs")
            c = counts(d, t)
            c.insert(0, "polarity", name)
            out.append(c)
    c = pd.concat(out, ignore_index=True)
    c.to_csv(a.pairs + "_counts.tsv", sep="\t", index=False, lineterminator="\n")
    print(c.to_string(index=False))


if __name__ == "__main__":
    main()
