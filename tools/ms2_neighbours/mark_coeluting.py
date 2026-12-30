"""Step 2. Marks pairs whose two nodes come from one run at nearly the same retention time (0.1 min).

  mark_coeluting.py --nodes FOLDER --pairs OUT/n

Such a pair is no independent evidence. In data independent acquisition the two spectra hold the same fragments because the ions were
broken together; in data dependent acquisition they are often two ions of one compound. The column coeluting is added to the pair tables."""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from neighbour_rule import COELUTION  # noqa: E402
from node_tables import POLARITY  # noqa: E402
from numba_or_plain import njit, prange  # noqa: E402


@njit(parallel=True, cache=True)
def coeluting(a, b, ptr, run, rt, minutes):
    out = np.zeros(len(a), np.bool_)
    for q in prange(len(a)):
        for x in range(ptr[a[q]], ptr[a[q] + 1]):
            for y in range(ptr[b[q]], ptr[b[q] + 1]):
                if run[x] == run[y] and abs(rt[x] - rt[y]) <= minutes:
                    out[q] = True
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nodes", required=True)
    p.add_argument("--pairs", required=True)
    a = p.parse_args()
    with np.load(os.path.join(a.nodes, "node_runs.npz")) as z:
        ptr, run, rt = z["ptr"].astype(np.int64), z["run"].astype(np.int64), z["rt"].astype(float)
    for name in POLARITY:
        f = f"{a.pairs}_pairs_{name}.parquet"
        if os.path.exists(f):
            d = pd.read_parquet(f)
            d["coeluting"] = coeluting(d.node_a.to_numpy(np.int64), d.node_b.to_numpy(np.int64), ptr, run, rt, COELUTION)
            d.to_parquet(f)
            print(name, "pairs", len(d), "co-eluting", int(d.coeluting.sum()))


if __name__ == "__main__":
    main()
