"""Step 2b. The height profile of every representative MS/MS: log heights of its spot over the files of the run, blanks left out.

  heights.py --out FOLDER

Two ions of one compound keep one ratio of heights in every file, so their log heights correlate. The tests that ask this (ion_of_named_class, companion)
need the profiles in the analysis step. Only the tables that extract.py made are read.

out: heights.npz   ptr  first value of each row of spec.parquet    h  natural logarithm of the height, nan where the height is 0 or missing"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BLANK = 2          # file kind, see extract.file_kinds


def profiles(run, aid, unit_keys, folder):
    """(ptr, h) over the rows (run, aid). run: ascending."""
    ptr, out, k = [np.zeros(1, np.int64)], [], 0
    for r in np.unique(run):
        base = os.path.join(folder, "runs", unit_keys[r])
        row = pd.read_parquet(base + ".parquet", columns=["aid"]).aid.to_numpy()
        with np.load(base + ".npz") as z:
            H = z["heights"][:, z["kinds"] != BLANK].astype(np.float32)
        o = np.argsort(row, kind="stable")
        a = aid[run == r]
        at = o[np.searchsorted(row[o], a)]
        assert (row[at] == a).all(), unit_keys[r]
        H = H[at]
        h = np.full(H.shape, np.nan, np.float32)
        np.log(H, out=h, where=H > 0)
        out.append(h.ravel())
        ptr.append(k + np.arange(1, len(a) + 1) * H.shape[1])
        k += h.size
    return np.concatenate(ptr), np.concatenate(out) if out else np.zeros(0, np.float32)


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    a = q.parse_args()
    f = lambda x: os.path.join(a.out, x)  # noqa: E731
    s = pd.read_parquet(f("spec.parquet"), columns=["run", "aid"])
    run = s.run.to_numpy()
    assert (np.diff(run) >= 0).all()
    keys = pd.read_parquet(f("runs2.parquet"), columns=["unit_key"]).unit_key.to_numpy()
    ptr, h = profiles(run, s.aid.to_numpy(), keys, a.out)
    with open(f("heights.npz.part"), "wb") as o:
        np.savez(o, ptr=ptr, h=h)
    os.replace(f("heights.npz.part"), f("heights.npz"))
    print("rows", len(run), "values", len(h), "above 0: %.3f" % np.isfinite(h).mean() if len(h) else "")


if __name__ == "__main__":
    main()
