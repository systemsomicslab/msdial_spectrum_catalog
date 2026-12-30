"""Step 0. Table of rare fragments: in what share of the spectra of one polarity a fragment, or a neutral loss, is seen.

  rare_fragments.py --nodes FOLDER_OR_TABLE --out rare          -> rare_pos.npz, rare_neg.npz

Bins of 0.01 Da; a bin counts its own spectra and those of both bins beside it. Spectra are cleaned as in the search. The share is the count
divided by the number of spectra that keep at least 3 peaks. Make the table once, from many different samples, and keep it: "rare" means rare among these spectra, so
pairs that were found with two tables cannot be compared. A small or one-sided node table makes common fragments of its own samples look
common everywhere, and fragments that it lacks look rare."""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from neighbour_rule import RARE  # noqa: E402
from node_tables import POLARITY, one_polarity, read_nodes  # noqa: E402
from numba_or_plain import njit  # noqa: E402
from spectrum_search import BIN, clean  # noqa: E402

WIDEST = 2500.0                # Da
SMALLEST = 3                   # peaks


@njit(cache=True)
def count(precursor, off, mz, loss, size):
    """Number of spectra per bin; a spectrum counts once in a bin."""
    c, last = np.zeros(size, np.int64), np.full(size, -1, np.int64)
    for i in range(len(precursor)):
        for k in range(off[i], off[i + 1]):
            b = int((precursor[i] - float(mz[k]) if loss else float(mz[k])) / BIN)
            if 0 <= b < size and last[b] != i:
                last[b] = i
                c[b] += 1
    return c


def shares(precursor, off, mz, intensity):
    """-> share per bin of the fragments and of the neutral losses, and the number of spectra behind it."""
    precursor = np.asarray(precursor, float)
    start, z, _ = clean(precursor, np.asarray(off, np.int64), np.asarray(mz, np.float32), np.asarray(intensity, np.float32))
    n, out = int((np.diff(start) >= SMALLEST).sum()), []
    for loss in (False, True):
        c = count(precursor, start, z, loss, int(round(WIDEST / BIN))).astype(float)
        out.append((np.convolve(c, np.ones(3), "same") / max(n, 1)).astype(np.float32))
    return out[0], out[1], n


def read_shares(path):
    with np.load(path) as z:
        if abs(float(z["bin"]) - BIN) > 1e-9:
            raise SystemExit(f"{path} has another bin width")
        return z["fragment"], z["loss"]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nodes", required=True)
    p.add_argument("--out", required=True, help="start of the file names")
    a = p.parse_args()
    q, off, mz, it = read_nodes(a.nodes)
    for name, ion in POLARITY.items():
        k, t, o, m, i = one_polarity(q, off, mz, it, ion)
        if not len(k):
            continue
        fragment, loss, n = shares(t.mz.to_numpy(), o, m, i)
        np.savez_compressed(f"{a.out}_{name}.npz", fragment=fragment, loss=loss, spectra=n, bin=BIN)
        print(name, "spectra", n, "bins that are not rare: fragments", int((fragment >= RARE).sum()), "losses", int((loss >= RARE).sum()))
        if n * RARE < 10:
            print("  warning: with so few spectra one or a few of them decide what is rare")


if __name__ == "__main__":
    main()
