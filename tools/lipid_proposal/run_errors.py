"""How far off are the MS/MS masses of each run? Measured on ions of known formula in the spectra of known lipids of the same run.

  python tools/lipid_proposal/run_errors.py --data DATA --to run_errors.tsv

DATA is the folder of tools/lipid_series (runs2.parquet, spec.parquet, runs/). The spectra are those that the lipid rules name; the ions are textbook ions of head groups, fatty acids and
sphingoid bases. Out: one row per run with at least RUN_IONS of them: unit_key, ions, ppm (median error), spread (median distance from it). The table holds numbers only, no name; what a pack
takes from it is said in `ms2_masses` of the format. No service is contacted."""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import chem, limits as L  # noqa: E402

IONS = {-1: ["C3H6O5P", "C16H31O2", "C18H33O2", "C18H31O2", "C18H35O2", "C20H31O2", "C22H31O2", "C6H10O8P", "C16H29O2", "C4H11NO4P"],
        1: ["C5H15NO4P", "C18H34N", "C27H45", "C4H5O2", "C5H12N", "C16H31O", "C18H33O", "C19H37O3", "C21H39O3"]}
SPECTRA, PEAK, NEAR = 400, 0.1, 0.03          # spectra of a run; of the strongest peak; Da


def errors_of_run(spectra, polarity):
    """ppm of the nearest strong peak to every ion. spectra: list of (m/z, intensity)."""
    ref, out = [chem.mass(f) - polarity * chem.ELECTRON for f in IONS[polarity]], []
    for m, w in spectra[:SPECTRA]:
        if len(m):
            m = m[w >= PEAK * w.max()]
            for v in ref:
                d = m - v
                i = np.abs(d).argmin()
                if abs(d[i]) < NEAR:
                    out.append(d[i] / v * 1e6)
    return np.array(out)


def summary(errors):
    """(median, median distance from it), or None with too few ions."""
    if len(errors) < L.RUN_IONS:
        return None
    m = float(np.median(errors))
    return m, float(np.median(np.abs(errors - m)))


def measure(folder, log=print):
    runs = pd.read_parquet(os.path.join(folder, "runs2.parquet")).set_index("run")
    s = pd.read_parquet(os.path.join(folder, "spec.parquet"), columns=["run", "aid", "tier", "fit", "adduct"])
    s = s[(s.tier.astype(str) == "rule") & (s.fit.astype(str) == "yes")]
    out = []
    for n, (run, g) in enumerate(s.groupby("run", sort=True), 1):
        unit = runs.unit_key[run]
        t = pd.read_parquet(os.path.join(folder, "runs", unit + ".parquet"), columns=["aid", "npk"])
        with np.load(os.path.join(folder, "runs", unit + ".npz")) as z:
            pm, pi = z["pmz"].astype(float), z["pit"].astype(float)
        off, at = np.r_[0, np.cumsum(t.npk.to_numpy())], pd.Series(np.arange(len(t)), index=t.aid)
        polarity = -1 if str(g.adduct.iloc[0]).endswith("-") else 1
        e = errors_of_run([(pm[off[k]:off[k + 1]], pi[off[k]:off[k + 1]]) for k in at[g.aid.to_numpy()[:SPECTRA]]], polarity)
        q = summary(e)
        if q:
            out.append(dict(unit_key=unit, ions=len(e), ppm=round(q[0], 2), spread=round(q[1], 2)))
        if n % 100 == 0:
            log(n, "runs")
    log("runs measured", len(out), "of", len(runs))
    return pd.DataFrame(out, columns=["unit_key", "ions", "ppm", "spread"])


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--data", required=True)
    q.add_argument("--to", required=True)
    a = q.parse_args(argv)
    measure(a.data, log=lambda *x: print(*x, flush=True)).to_csv(a.to, sep="\t", index=False, lineterminator="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
