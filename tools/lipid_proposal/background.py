"""How common is an ion among the spectra of known lipid classes? The table that the verifier asks.

  python tools/lipid_proposal/background.py --data DATA --to background.parquet

DATA is the folder of tools/lipid_series (nodes.parquet, node_peaks.npz, runs2.parquet, spec.parquet). For every class that the lipid rules name (its relatives with another link or
another number of hydroxyl groups together, and its lyso form) the table holds the share of its spectra with a peak within 5 mDa of a mass, every 2 mDa, for ions and for losses
from the precursor; at three strengths, because a trace of phosphocholine is common and a base peak of it is not. Classes with fewer than LEAST spectra are left out. The table comes from measured data and from names: it stays local.

`Background` answers questions. A class counts once, however many spectra it has. For a blind test the hidden class is left out."""
from __future__ import annotations

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import limits as L  # noqa: E402

STEP, WIDTH = 0.002, 0.005          # Da
LEVELS = (0.02, 0.1, 0.5)           # of the strongest fragment
LEAST, SPECTRA = 20, 2000           # spectra of a class; more are drawn at random
KEEP = 0.02                         # smaller shares are not stored


def relatives(name):
    """'PC O-' -> 'PC', 'Cer ;O2' -> 'Cer' (the rule of tools/lipid_series), and 'LPC' -> 'PC', 'MLCL' -> 'CL': one name per head group."""
    x = re.sub(r" (?:[OP]-|;O\d+)", "", name)
    x = re.sub(r"^(?:ML|DL)(?=CL$)", "", x)
    return re.sub(r"^L(?=(?:P[ACEGIS]|DG[A-Z]{2}|NAP[ES])$)", "", x)


def shares(spectra):
    """spectra: list of arrays (masses of one spectrum). Returns (bins, share of the spectra with a peak within WIDTH of the bin)."""
    k = int(round(WIDTH / STEP))
    rows, cols = [], []
    for i, m in enumerate(spectra):
        b = np.unique((np.rint(np.asarray(m) / STEP).astype(np.int64)[:, None] + np.arange(-k, k + 1)[None, :]).ravel())
        rows.append(np.full(len(b), i))
        cols.append(b)
    if not cols:
        return np.zeros(0, int), np.zeros(0)
    b, n = np.unique(np.concatenate(cols), return_counts=True)
    s = n / len(spectra)
    return b[s >= KEEP], s[s >= KEEP]


def table(groups):
    """groups: {(polarity, class): [(masses, share of the strongest fragment, precursor), ...]}."""
    out = []
    for (p, g), v in sorted(groups.items()):
        for level in LEVELS:
            for kind in ("ion", "loss"):
                b, s = shares([(np.asarray(m) if kind == "ion" else q - np.asarray(m))[np.asarray(w) >= level] for m, w, q in v])
                out.append(pd.DataFrame(dict(polarity=p, kind=kind, level=level, group=g, spectra=len(v), bin=b, share=s)))
    return pd.concat(out, ignore_index=True)


class Background:
    def __init__(self, t, leave_out=()):
        t = t[~t.group.isin(set(leave_out))]
        self.n = t.groupby("polarity").group.nunique().to_dict()
        self.by = {k: g.set_index("bin").sort_index() for k, g in t.groupby(["polarity", "kind", "level"])}

    def classes(self, value, kind, polarity, intensity=LEVELS[0]):
        """{class: share of its spectra with this ion or loss, at least as strong as the highest level that `intensity` reaches}."""
        g = self.by.get((polarity, kind, max([x for x in LEVELS if x <= intensity], default=LEVELS[0])))
        b = int(round(value / STEP))
        if g is None or b not in g.index:
            return {}
        x = g.loc[[b]]
        return dict(zip(x.group, x.share))

    def share(self, value, kind, polarity, intensity=LEVELS[0]):
        """Mean over the classes; None without a class of this polarity."""
        n = self.n.get(polarity, 0)
        return sum(self.classes(value, kind, polarity, intensity).values()) / n if n else None


def read(path, leave_out=()):
    return Background(pd.read_parquet(path), leave_out)


def from_series(folder, log=print):
    n = pd.read_parquet(os.path.join(folder, "nodes.parquet"), columns=["lead", "ion", "mz", "rule_class", "trap"])
    with np.load(os.path.join(folder, "node_peaks.npz")) as z:
        off, pm, pi = z["off"], z["mz"].astype(float), z["it"]
    g = np.array([relatives(x) for x in n.rule_class.astype(str)])
    ok = (g != "") & ~np.char.startswith(g, "named") & ~n.trap.to_numpy(bool)
    rng, out = np.random.default_rng(20261231), {}
    for p in (1, -1):
        for c in np.unique(g[ok & (n.ion == p).to_numpy()]):
            at = np.flatnonzero(ok & (n.ion == p).to_numpy() & (g == c))
            if len(at) < LEAST:
                continue
            v = []
            for i in np.sort(rng.permutation(at)[:SPECTRA]):
                m, w, q = pm[off[i]:off[i + 1]], pi[off[i]:off[i + 1]], n.mz[i]
                k = m < q - L.BELOW_PRECURSOR
                if k.any():
                    v.append((m[k], w[k] / w[k].max(), q))
            if len(v) >= LEAST:
                out[(p, str(c))] = v
    log("classes", {p: sum(k[0] == p for k in out) for p in (1, -1)})
    return table(out)


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--data", required=True)
    q.add_argument("--to", required=True)
    a = q.parse_args(argv)
    from_series(a.data).to_parquet(a.to, index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
