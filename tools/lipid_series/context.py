"""Step 1b. What the public catalog says about each run (read only): title, licence, species, chromatography; and the acquisition mode from the run's own file list.

  context.py --out FOLDER --catalog CATALOG.sqlite

in : FOLDER/runs.parquet; the catalog of msdial_repository_catalog (tables study, analysis_unit, sample, sample_context), opened with mode=ro; <workspace>/output/analysis_files.csv
out: FOLDER/context.json {unit_key: {...}}. Runs that are in the file already are not looked up again."""
from __future__ import annotations

import argparse
import collections
import csv
import os
import sqlite3
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from files import read_json, write_json  # noqa: E402

DIA = {"SWATH", "AIF", "MSE", "DIA", "ALLIONS", "ZTSCAN"}


def acquisition(folder):
    modes, ends = collections.Counter(), collections.Counter()
    try:
        with open(os.path.join(folder, "output", "analysis_files.csv"), encoding="utf-8-sig", newline="") as h:
            for x in csv.DictReader(h):
                modes[(x.get("acquisition_type") or "").strip().upper().replace(" ", "")] += 1
                ends[os.path.splitext(x.get("file_path") or "")[1].lower()] += 1
    except OSError:
        return "unclear", ""
    return ("DDA" if set(modes) == {"DDA"} else "DIA" if modes and set(modes) <= DIA else "unclear"), ends.most_common(1)[0][0] if ends else ""


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--out", required=True)
    q.add_argument("--catalog", required=True)
    a = q.parse_args()
    f = os.path.join(a.out, "context.json")
    R = read_json(f) if os.path.exists(f) else {}
    runs = pd.read_parquet(os.path.join(a.out, "runs.parquet"))
    c = sqlite3.connect("file:" + a.catalog.replace("\\", "/") + "?mode=ro", uri=True)
    t0 = time.time()
    units = {}
    for i, r in enumerate(runs.itertuples()):
        if r.unit_key in R:
            continue
        s = c.execute("select study_id, title, license from study where accession=?", (r.accession,)).fetchone()
        x = dict(accession=r.accession, title=s[1] if s else "", licence=s[2] if s else "", chromatography="", species=[], other={})
        if s:
            if r.unit not in units:
                ch = c.execute("select chromatography from analysis_unit where unit_id=?", (r.unit,)).fetchone()
                seen = collections.defaultdict(collections.Counter)
                for (pk,) in c.execute("select sample_pk from sample where unit_id=? limit 80", (r.unit,)).fetchall():
                    for k, v in c.execute("select category, value from sample_context where sample_pk=?", (pk,)):
                        seen[k][v] += 1
                units[r.unit] = (ch[0] if ch else "", {k: [y for y, _ in v.most_common(8)] for k, v in seen.items()})
            x["chromatography"] = units[r.unit][0] or ""
            x["species"] = units[r.unit][1].get("species", [])
            x["other"] = {k: v[:4] for k, v in units[r.unit][1].items() if k != "species"}
        x["mode"], x["raw"] = acquisition(r.workspace)
        R[r.unit_key] = x
        if i % 50 == 0:
            print(i, round(time.time() - t0), "s", flush=True)
            write_json(R, f + ".part", ensure_ascii=False)
            os.replace(f + ".part", f)
    write_json(R, f + ".part", ensure_ascii=False, indent=0)
    os.replace(f + ".part", f)
    v = [R[k] for k in runs.unit_key]
    print("runs", len(v), "without species", sum(not x["species"] for x in v), collections.Counter(x["mode"] for x in v), collections.Counter(x["chromatography"] for x in v), collections.Counter(x["raw"] for x in v))


if __name__ == "__main__":
    main()
