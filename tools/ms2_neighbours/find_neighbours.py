"""Step 1. All pairs of nodes that fit rule A, with a mark for rule B (neighbour_rule.py; docs/ms2_neighbours.md).

  find_neighbours.py --nodes FOLDER_OR_TABLE --rare rare --out OUT/n [--adduct] [--threads 8]

--rare: start of the names of the two tables of rare_fragments.py. --adduct adds the column adduct (same, different, unknown).

out: n_pairs_pos.parquet, n_pairs_neg.parquet   node_a, node_b (the heavier one), difference, cosine, matched, rare_matched, same_mass, rule_B
     n_nodes_pos.parquet, n_nodes_neg.parquet   node, facts of the node, peaks after cleaning
     n_settings.json                            limits and checksums of the tables of rare fragments
The two filters "both precursors >= 400" and "not co-eluting" are not applied here: mark_coeluting.py and count_neighbours.py do it, because
pairs that miss them can still serve other questions (two ion forms of one compound)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import neighbour_rule as R  # noqa: E402
from node_tables import POLARITY, one_polarity, read_adducts, read_nodes  # noqa: E402
from rare_fragments import read_shares  # noqa: E402
from spectrum_search import neighbours  # noqa: E402

COLUMNS = ["node_a", "node_b", "difference", "cosine", "matched", "rare_matched", "same_mass", "rule_B"]


def pair_table(node, t, off, mz, it, fragment, loss, adducts=None, **k):
    """Pairs and nodes of one polarity, by node number."""
    d, peaks = neighbours(t.mz.to_numpy(), off, mz, it, fragment, loss, R.RULES["A"], **k)
    b = R.RULES["B"]
    d["node_a"], d["node_b"] = node[d.a.to_numpy()], node[d.b.to_numpy()]
    d["rule_B"] = (d.cosine >= b.cosine) & (d.matched >= b.matched) & (d.rare_matched >= b.rare)
    d, t = d[COLUMNS].copy(), t.assign(peaks=peaks)
    t.insert(0, "node", node)
    if adducts is not None:
        t["adduct"] = adducts[node].astype(str)
        d["adduct"] = R.adduct_state(adducts[d.node_a.to_numpy()], adducts[d.node_b.to_numpy()])
    return d, t


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nodes", required=True)
    p.add_argument("--rare", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--adduct", action="store_true")
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()
    t0 = time.time()

    def say(*x):
        print("[%5.0f s]" % (time.time() - t0), *x, flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    q, off, mz, it = read_nodes(a.nodes)
    adducts, sums = read_adducts(a.nodes) if a.adduct else None, {}
    for name, ion in POLARITY.items():
        node, t, o, m, i = one_polarity(q, off, mz, it, ion)
        if not len(node):
            continue
        f = f"{a.rare}_{name}.npz"
        with open(f, "rb") as h:
            sums[name] = hashlib.sha256(h.read()).hexdigest()
        d, t = pair_table(node, t, o, m, i, *read_shares(f), adducts, threads=a.threads, say=say)
        d.to_parquet(f"{a.out}_pairs_{name}.parquet")
        t.to_parquet(f"{a.out}_nodes_{name}.parquet")
        say(name, "nodes", len(t), "pairs of rule A", len(d), "of them rule B", int(d.rule_B.sum()))
    limits = dict(rules={k: r._asdict() for k, r in R.RULES.items()}, rare=R.RARE, tolerance=R.TOLERANCE, same_mass=R.SAME_MASS, largest_difference=R.LARGEST_DIFFERENCE)
    with open(a.out + "_settings.json", "w", encoding="utf-8", newline="\n") as h:
        json.dump(dict(limits, adduct=a.adduct, rare_tables_sha256=sums), h, indent=1)


if __name__ == "__main__":
    main()
