"""Step 1. One pass over the finished MS-DIAL runs: read the alignment table of each run once and keep what the later steps need.

Only the Height table is read (it holds the representative MS/MS too): the corrected one where a run has it, with its mass-fit marks
and name corrections; otherwise the exported one, and the mass fit is judged here by the same rule. A run that was read before is not
read again as long as its source file has the same size and time, so the step can be repeated when more runs are finished.

  extract.py --runs valid.json --out FOLDER [--workers 8] [--leave-out ACCESSION ...]

Out, one pair of files per run in FOLDER/runs: <unit_key>.parquet (one row per alignment spot) and <unit_key>.npz (MS/MS peaks,
heights per file, file types). FOLDER/runs.parquet lists the runs in a fixed order."""
from __future__ import annotations

import argparse
import csv
import concurrent.futures as cf
import hashlib
import json
import multiprocessing as mp
import os
import re
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from files import read_json, read_text  # noqa: E402
from masses import instrument_class, ion_mz, vendor  # noqa: E402

VERSION = 3
TIER = {"lipid rules": "rule", "MS/MS library, strict": "strict", "MS/MS library, broad": "broad", "in-silico MS/MS": "silico"}
COLUMNS = ("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Fill %", "MS/MS assigned", "Reference m/z", "Formula", "Ontology",
           "INCHIKEY", "MS/MS matched", "Comment", "Isotope tracking weight number", "S/N average", "MS1 isotopic spectrum", "MS/MS spectrum", "Evidence source", "Spectrum reference file name")
GRID = np.arange(-25, 25.01, 0.1)
BLANK = re.compile(r"blank|blk", re.I)


def _mode(y, h):
    return float(GRID[np.exp(-0.5 * ((GRID[:, None] - y[None, :]) / h) ** 2).sum(1).argmax()])


def mass_shift(errors, width, limit):
    """Mass shift of a run in ppm: mode of the errors of the reliable compounds; None if there are fewer than 20 or it is unstable."""
    y = np.asarray(errors, float)
    y = y[np.abs(y) < 30]
    if len(y) < 20:
        return None
    rng = np.random.default_rng(0)
    if np.std([_mode(rng.choice(y, len(y)), width) for _ in range(20)]) > 1:
        return None
    m = _mode(y, width)
    e = np.abs(y - m)
    return None if ((e > limit) & (e <= 1.5 * limit)).sum() > 0.4 * max(1, (e <= limit / 2).sum()) else m


def _peaks(text):
    if not text or text == "null":
        return None
    a = np.array(text.replace(":", " ").split(), dtype="S24").astype(np.float64)
    return a.reshape(-1, 2)


def _num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def file_kinds(names, types):
    """0 sample, 1 pooled QC, 2 blank, 3 standard or other. The table's own file type first; a name with 'blank' or 'blk' is a blank."""
    out = []
    for n, t in zip(names, types):
        t = t.strip().lower()
        out.append(2 if t == "blank" or BLANK.search(n) else 0 if t == "sample" else 1 if t == "qc" else 3)
    return np.array(out, np.int8)


def parse(text, marks=None, corrections=None, orbitrap=True):
    """Alignment table (text) -> (spots, arrays, shift). marks: {id: (tier, fits)} of the mass-fit table, None = judge here."""
    lines = text.split("\n")
    head = lines[4].rstrip("\r").split("\t")
    at = {c: head.index(c) for c in COLUMNS}
    first = head.index("Candidates reference matched") + 1 if "Candidates reference matched" in head else max(at.values()) + 1
    types = lines[1].rstrip("\r").split("\t")
    keep = [j for j in range(first, len(head)) if j < len(types) and types[j].strip() and types[j].strip().lower() not in ("na", "average", "stdev")]
    names = [head[j] for j in keep]
    kinds = file_kinds(names, [types[j] for j in keep])
    column = {n: k for k, n in enumerate(names)}
    rows, mzs, its, heights = [], [], [], []
    for line in lines[5:]:
        if not line:
            continue
        p = line.rstrip("\r").split("\t")
        q = _peaks(p[at["MS/MS spectrum"]])
        iso = _peaks(p[at["MS1 isotopic spectrum"]])
        i1 = i2 = np.nan
        if iso is not None and len(iso) >= 2 and iso[0, 1] > 0:
            i1 = iso[1, 1] / iso[0, 1]
            i2 = iso[2, 1] / iso[0, 1] if len(iso) > 2 else np.nan
        ev, co = p[at["Evidence source"]], p[at["Comment"]]
        tier = ""
        if p[at["MS/MS matched"]] == "True":
            tier = {"RuleBased": "rule", "InSilico": "silico"}.get(ev, "")
            if ev == "ReferenceSpectrum":
                tier = {"msp_high_quality": "strict", "msp_low_quality": "broad"}.get(co.split("Annotation method: ")[-1].split(";")[0], "")
        name = p[at["Metabolite name"]]
        rows.append((int(p[at["Alignment ID"]]), _num(p[at["Average Mz"]]), _num(p[at["Average Rt(min)"]]), _num(p[at["Fill %"]]), _num(p[at["S/N average"]]), i1, i2,
                     int(_num(p[at["Isotope tracking weight number"]]) or 0) if p[at["Isotope tracking weight number"]] not in ("", "null") else 0,
                     0 if q is None else len(q), p[at["Adduct type"]], "" if name == "null" or name.startswith("Unknown") else name, p[at["Formula"]].replace("null", ""),
                     p[at["Ontology"]].replace("null", ""), p[at["INCHIKEY"]].replace("null", "")[:14], ev.replace("null", ""), tier, _num(p[at["Reference m/z"]]), column.get(p[at["Spectrum reference file name"]], -1)))
        if q is not None:
            mzs.append(q[:, 0].astype(np.float32))
            its.append(q[:, 1].astype(np.float32))
        heights.append([_num(p[j]) if j < len(p) else np.nan for j in keep])
    s = pd.DataFrame(rows, columns=["aid", "mz", "rt", "fill", "sn", "iso1", "iso2", "isotope_row", "npk", "adduct", "name", "formula", "ontology", "ik", "evidence", "tier", "ref", "file"])
    s["ion"] = np.array([1 if a.endswith("+") else -1 if a.endswith("-") else 0 for a in s.adduct], np.int8)
    limit = 5.0 if orbitrap else 10.0
    expected = np.array([ion_mz(f, a) if t else np.nan for f, a, t in zip(s.formula, s.adduct, s.tier)], float)
    far = ~(np.abs(s.mz.to_numpy() - expected) <= 0.0105)
    ref = s.ref.to_numpy()
    expected = np.where(far, np.where(ref > 0, ref, np.nan), expected)
    err = np.where(s.tier != "", (s.mz.to_numpy() - expected) / expected * 1e6, np.nan)
    if marks is None:
        good = {}
        for t, n, a, e in zip(s.tier, s.name, s.adduct, err):
            if t in ("rule", "strict") and e == e:
                good.setdefault((t, n.split("|")[0], a), []).append(e)
        shift = mass_shift([np.median(v) for v in good.values()], 1.0 if orbitrap else 2.0, limit) if good else None
        s["fit"] = ["" if t == "" else "not checked" if shift is None or e != e else "yes" if abs(e - shift) <= limit else "no" for t, e in zip(s.tier, err)]
    else:
        table, shift = marks
        s["fit"] = [table.get(a, (t, "not checked"))[1] if t else "" for a, t in zip(s.aid, s.tier)]
    for a, (n, f, o) in (corrections or {}).items():
        k = np.flatnonzero(s.aid.to_numpy() == a)
        if len(k):
            s.loc[k[0], ["name", "formula", "ontology", "fit"]] = [n, f, o, "yes"]
    s["corrected_name"] = s.aid.isin(list(corrections or {}))
    s["kind_of_error"] = err.astype(np.float32)
    arrays = dict(pmz=np.concatenate(mzs) if mzs else np.zeros(0, np.float32), pit=np.concatenate(its) if its else np.zeros(0, np.float32),
                  heights=np.array(heights, np.float32).reshape(len(rows), len(keep)), kinds=kinds, files=np.array(names, dtype=np.str_))
    return s.drop(columns=["ref"]), arrays, shift


def content_hash(s, a):
    """Two runs with the same spots and the same MS/MS are copies of each other, whatever their file names are."""
    h = hashlib.sha1()
    for x in (s.mz.to_numpy(), s.rt.to_numpy(), s.npk.to_numpy(), a["pmz"], a["pit"]):
        h.update(np.ascontiguousarray(x).tobytes())
    return h.hexdigest()


def sources(d):
    base = d["align_msp"][0][0].rsplit(".", 1)[0]
    c = os.path.join(os.path.dirname(base), "corrected")
    t = os.path.join(c, os.path.basename(base) + "_Height.txt")
    return (t if os.path.exists(t) else base + "_Height.txt"), os.path.join(c, "library_match_mass_fit.tsv"), os.path.join(c, "annotation_corrections.tsv")


_lock = None


def _init(lock):
    global _lock
    _lock = lock


def one(job):
    """Read (one reader at a time), parse and store one run."""
    d, out = job
    t0 = time.time()
    table, fit, corr = sources(d)
    corrected = os.sep + "corrected" + os.sep in table
    base = os.path.join(out, "runs", d["unit_key"])
    st = os.stat(table)
    has_fit = corrected and os.path.exists(fit)
    stamp = [VERSION, table, st.st_size, int(st.st_mtime), os.stat(fit).st_size if has_fit else 0]
    info = base + ".json"
    if os.path.exists(info):
        old = read_json(info)
        if old["stamp"] == stamp:
            return dict(old, read=False)
    with _lock:
        with open(table, "rb") as h:
            text = h.read()
        marks = read_text(fit) if has_fit else None
        fixes = read_text(corr) if corrected and os.path.exists(corr) else None
    if marks is not None:
        t, shift = {}, None
        for x in csv.DictReader(marks.split("\n"), delimiter="\t"):
            t[int(x["Alignment ID"])] = (TIER[x["Evidence"]], x["Mass fits"])
            shift = x["Run shift (ppm)"] or None
        marks = (t, None if shift is None else float(shift))
    if fixes is not None:
        fixes = {int(x["Alignment ID"]): (x["Metabolite name (corrected)"], x["Formula (corrected)"], x["Ontology (corrected)"])
                 for x in csv.DictReader(fixes.split("\n"), delimiter="\t") if x["Alignment ID"]}
    cls = instrument_class(d["instrument"])
    s, a, shift = parse(text.decode("utf-8-sig", "replace"), marks, fixes, cls == "Orbitrap")
    if (s.ion == 0).any():
        s.loc[s.ion == 0, "ion"] = 1 if str(d["ion_mode"]).lower().startswith("pos") else -1
    if marks is not None and fixes:
        s.loc[s.corrected_name, "fit"] = "yes"
    for c in ("adduct", "name", "formula", "ontology", "ik", "evidence", "tier", "fit"):
        s[c] = s[c].astype("category")
    s.to_parquet(base + ".parquet.part")
    os.replace(base + ".parquet.part", base + ".parquet")
    with open(base + ".npz.part", "wb") as h:
        np.savez(h, **a)
    os.replace(base + ".npz.part", base + ".npz")
    r = dict(unit_key=d["unit_key"], accession=d["accession"], repository=d["repository"], unit=d["catalog_unit_id"], campaign=d["campaign"], ion_mode=d["ion_mode"],
             instrument=d["instrument"], cls=cls, vendor=vendor(d["instrument"]), workspace=d["workspace"], corrected=corrected, mass_fit_from="release mark" if marks is not None else "this step",
             shift=shift, spots=len(s), ms2=int((s.npk > 0).sum()), files=int(a["heights"].shape[1]), blanks=int((a["kinds"] == 2).sum()), samples=int((a["kinds"] == 0).sum()),
             listed_files=d.get("csv_rows"), corrected_names=int(s.corrected_name.sum()), isotope_rows=int((s.isotope_row > 0).sum()), content=content_hash(s, a), stamp=stamp)
    with open(info + ".part", "w", encoding="utf-8") as h:
        json.dump(r, h, ensure_ascii=False)
    os.replace(info + ".part", info)
    return dict(r, read=True, seconds=round(time.time() - t0, 1))


def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--runs", required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--workers", type=int, default=8)
    q.add_argument("--limit", type=int, default=0)
    q.add_argument("--leave-out", nargs="*", default=[])
    a = q.parse_args()
    os.makedirs(os.path.join(a.out, "runs"), exist_ok=True)
    runs = [d for d in read_json(a.runs) if d["accession"] not in a.leave_out]
    # fixed order, so that numbers and ties do not depend on the order of the list
    runs.sort(key=lambda d: (d["repository"], d["accession"], d["unit_key"]))
    if a.limit:
        runs = runs[: a.limit]
    t0, R = time.time(), []
    with cf.ProcessPoolExecutor(a.workers, initializer=_init, initargs=(mp.Lock(),)) as x:
        for i, r in enumerate(x.map(one, [(d, a.out) for d in runs]), 1):
            R.append(r)
            if i % 25 == 0:
                print(i, "runs", round(time.time() - t0), "s", flush=True)
    r = pd.DataFrame(R)
    print("read now", int(r.pop("read").sum()), "of", len(r))
    seen, dup = {}, []
    for i, c in enumerate(r.content):
        dup.append(seen.get(c, -1))
        seen.setdefault(c, i)
    r["dup_of"] = dup
    r["run"] = np.arange(len(r))
    r["shift"] = r["shift"].astype(float)
    r.drop(columns=["stamp"] + (["seconds"] if "seconds" in r else [])).to_parquet(os.path.join(a.out, "runs.parquet"))
    u = r[r.dup_of < 0]
    print(json.dumps(dict(runs=len(r), studies=int(r.accession.nunique()), files=int(r.files.sum()), spots=int(r.spots.sum()), ms2=int(r.ms2.sum()), copies_left_out=int((r.dup_of >= 0).sum()),
                          runs_used=len(u), studies_used=int(u.accession.nunique()), corrected=int(r.corrected.sum()), corrected_names=int(r.corrected_names.sum()), isotope_rows=int(r.isotope_rows.sum()),
                          runs_with_blanks=int((u.blanks > 0).sum()))))


if __name__ == "__main__":
    main()
