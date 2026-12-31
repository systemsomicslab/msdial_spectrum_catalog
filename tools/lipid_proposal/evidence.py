"""Evidence beside the MS/MS: ion forms, isotopes, charge, retention, blanks, series that are the same compounds, neighbours, occurrence.

Every function takes plain rows and computes from them alone, so a pack for sharing is computed from the spectra of the allowed studies and not cut out of a larger one."""
from __future__ import annotations

import collections

import numpy as np
import pandas as pd

from . import chem, limits as L

C_SHARE = 0.0107 / 0.9893          # 13C / 12C


def number(x, digits=4):
    """A float for the pack; None for nan."""
    return None if x is None or not np.isfinite(x) else round(float(x), digits)


# ------------------------------------------------------------------ partner ions
def correlation(a, b):
    """r of the log heights over the files that hold both ions; nan with fewer than FILES."""
    k = (a > 0) & (b > 0)
    if k.sum() < L.FILES:
        return np.nan
    x, y = np.log(a[k]), np.log(b[k])
    return np.nan if x.std() < 1e-3 or y.std() < 1e-3 else float(np.corrcoef(x, y)[0, 1])


def pair_tolerance(mz, accuracy):
    return float(np.clip(np.sqrt(2) * mz * L.PRECURSOR[accuracy] * 1e-6, *L.PRECURSOR_RANGE))


def partners(rows, spots, polarity, accuracy):
    """Partner ions of the spectra of one run. rows: list of dict(key, spot = row in spots); spots: dict(mz, rt, heights without blanks).

    Returns [(key, tested, {(number of the difference, number of the displacement), ...})]; displacement 0 = true masses, 1 to 6 = displaced (chance level)."""
    want = np.array([d for d, _ in chem.form_differences(polarity)])
    shift = np.r_[0.0, chem.DISPLACED]
    tested = spots["heights"].shape[1] >= L.FILES
    out = []
    for r in rows:
        i = r["spot"]
        near = np.flatnonzero((np.abs(spots["rt"] - spots["rt"][i]) <= L.SAME_TIME) & (np.arange(len(spots["mz"])) != i))
        hit = set()
        if tested and len(near):
            d = spots["mz"][i] - spots["mz"][near]
            e = np.abs(d[:, None, None] - want[None, :, None] - shift[None, None, :]) <= pair_tolerance(spots["mz"][i], accuracy)
            for x in np.flatnonzero(e.any((1, 2))):
                if correlation(spots["heights"][i], spots["heights"][near[x]]) >= L.CORRELATION:
                    hit |= {(int(a), int(b)) for a, b in zip(*np.nonzero(e[x]))}
        out.append((r["key"], tested, hit))
    return out


def ion_forms(rows, polarity):
    """rows: list of dict(member, run, partner_tested, partner_hits, adduct = the ion form that MS-DIAL gave a spectrum without any name, else '')."""
    seen, runs = collections.defaultdict(set), collections.defaultdict(set)
    for r in rows:
        for k in r["partner_hits"]:
            seen[k].add(r["member"])
            runs[k].add(r["run"])
    found, support = [], collections.Counter()
    for a, (d, pairs) in enumerate(chem.form_differences(polarity)):
        k = len(seen.get((a, 0), ()))
        if k < L.LEAST_MEMBERS:
            continue
        chance = [len(seen.get((a, b), ())) for b in range(1, len(chem.DISPLACED) + 1)]
        found.append(dict(difference=round(d, 4), members=k, runs=len(runs[(a, 0)]), members_by_chance=round(float(np.mean(chance)), 2), this_and_partner=[list(p) for p in pairs]))
        support.update({p[0] for p in pairs})
    default = "[M+H]+" if polarity > 0 else "[M-H]-"
    given = collections.Counter(r["adduct"] for r in rows if r["adduct"])
    return dict(partners=sorted(found, key=lambda x: (-x["members"], x["difference"])), forms_by_number_of_partners=[dict(form=k, partners=v) for k, v in sorted(support.items(), key=lambda x: (-x[1], x[0]))],
                spectra=len(rows), spectra_with_a_partner_test=sum(bool(r["partner_tested"]) for r in rows),
                given_by_msdial=[dict(form=k, spectra=v) for k, v in sorted(given.items(), key=lambda x: (-x[1], x[0]))])


def two_below(rows, spots, accuracy):
    """Is the precursor the M+2 peak of another ion? In the same run, at the same time, an ion lies 13C2 (2.0067) below, not H2 (2.0157), it is at least twice as tall, and with
    enough files both have one height profile. rows: list of dict(key, spot); spots: dict(mz, rt, heights without blanks). Returns [(key, bool)]."""
    out = []
    for r in rows:
        i = r["spot"]
        near = np.flatnonzero((np.abs(spots["rt"] - spots["rt"][i]) <= L.SAME_TIME) & (np.abs(spots["mz"][i] - spots["mz"] - 2 * chem.C13) <= pair_tolerance(spots["mz"][i], accuracy)))
        hit = False
        for j in near:
            a, b = spots["heights"][i], spots["heights"][j]
            k = (a > 0) & (b > 0)
            c = correlation(a, b)
            hit |= bool(k.any() and np.median(a[k] / b[k]) <= L.TWO_BELOW_HEIGHT and (np.isnan(c) or c >= L.CORRELATION))
        out.append((r["key"], hit))
    return out


# ------------------------------------------------------------------ are the MS/MS masses of the runs right?
def ms2_masses(rows):
    """rows: list of dict(member, run, accuracy, run_ppm, run_spread), the last two nan when the run was not measured (run_errors.py). One statement for a series.

    A run is off when its error or its spread is above the limit of a formula. A member is off when at least half of its spectra from measured runs come from such runs."""
    d = pd.DataFrame([{k: r[k] for k in ("member", "run", "accuracy", "run_ppm", "run_spread")} for r in rows])
    d["measured"] = np.isfinite(d.run_ppm.astype(float))
    d["off"] = d.measured & ((d.run_ppm.abs() > d.accuracy.map(L.RUN_ERROR)) | (d.run_spread > d.accuracy.map(L.RUN_ERROR)))
    m = d.groupby("member").agg(n=("measured", "size"), measured=("measured", "sum"), off=("off", "sum"))
    off = (m.off > 0) & (m.off >= 0.5 * m.measured)
    known = (m.measured >= 0.5 * m.n) & ~off
    runs = d.drop_duplicates("run")
    ppm = runs.run_ppm[runs.measured].to_numpy(float)
    status = "shifted" if off.mean() > L.OFF + 1e-9 else "reliable" if known.mean() >= L.SHARE_OF_MEMBERS - 1e-9 else "not measured"
    return dict(status=status, members=len(m), members_measured=int((m.measured >= 0.5 * m.n).sum()), members_off=int(off.sum()), runs=len(runs), runs_measured=len(ppm), runs_off=int(runs.off.sum()),
                median_ppm=number(np.median(ppm), 1) if len(ppm) else None, low_ppm=number(ppm.min(), 1) if len(ppm) else None, high_ppm=number(ppm.max(), 1) if len(ppm) else None)


# ------------------------------------------------------------------ single members
def isotopes(rows):
    """Median MS1 isotope ratios of the member, and the carbon number that M+1 would mean if only carbon counted."""
    a, b = [np.array([r[k] for r in rows if np.isfinite(r[k])]) for k in ("iso1", "iso2")]
    if not len(a):
        return None
    m1 = float(np.median(a))
    return dict(m1=number(m1), m2=number(np.median(b)) if len(b) else None, spectra=len(a), carbons_from_m1=number(m1 / C_SHARE, 1))


def charge(rows):
    """Spectra with a sign of two or more charges: a partner or a peak half a unit away, or fragments above the precursor."""
    return dict(spectra=len(rows), spectra_with_a_sign_of_more_than_one=sum(bool(r["multiple_charge"]) for r in rows))


def blank(rows):
    v = np.array([r["blank_ratio"] for r in rows if np.isfinite(r["blank_ratio"])])
    if not len(v):
        return dict(status="not tested", spectra=0, median_ratio=None, share_at_blank_level=None)
    s = float((v >= L.BLANK_LEVEL).mean())
    return dict(status="at blank level" if s >= 0.5 else "above blank", spectra=len(v), median_ratio=number(np.median(v), 3), share_at_blank_level=number(s, 3))


# ------------------------------------------------------------------ retention
def fit(c, db, rt):
    """RT = a + b c + d db by least squares; d only where the double bonds vary and two degrees of freedom are left. dict or None."""
    c, db, rt = [np.asarray(x, float) for x in (c, db, rt)]
    if len(np.unique(c)) < L.LEAST_CARBONS or len(rt) < L.LEAST_COMPOSITIONS:
        return None
    one = np.ones(len(rt))
    X = np.c_[one, c]
    if len(np.unique(db)) > 1 and len(rt) >= 5 and np.linalg.matrix_rank(np.c_[one, c, db]) == 3:
        X = np.c_[X, db]
    k = np.linalg.lstsq(X, rt, rcond=None)[0]
    left, total = float(((rt - X @ k) ** 2).sum()), float(((rt - rt.mean()) ** 2).sum())
    return dict(intercept=float(k[0]), per_carbon=float(k[1]), per_double_bond=float(k[2]) if len(k) > 2 else np.nan, r2=1 - left / total if total > 0 else np.nan)


def retention(rows):
    """rows: list of dict(run, study, member, c, db, rt, hilic). One regression per run that holds enough members."""
    hilic = len({r["run"] for r in rows if r["hilic"]})
    d = pd.DataFrame([{k: r[k] for k in ("run", "study", "member", "c", "db", "rt")} for r in rows if not r["hilic"]], columns=["run", "study", "member", "c", "db", "rt"])
    out, best = [], None
    for _, g in d.groupby("run", sort=True):
        g = g.groupby("member", sort=True).agg(c=("c", "first"), db=("db", "first"), rt=("rt", "median"), study=("study", "first")).reset_index()
        f = fit(g.c, g.db, g.rt)
        if f:
            out.append(dict(f, study=g.study[0]))
            if best is None or len(g) > len(best[0]):
                best = g, f
    if not out:
        return dict(runs=0, runs_left_out_hilic=hilic, studies=[])
    t = pd.DataFrame(out)

    def three(v, digits):
        v = v[np.isfinite(v)]
        return None if not len(v) else dict(median=number(np.median(v), digits), low=number(np.min(v), digits), high=number(np.max(v), digits), runs=len(v))
    g, f = best
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = t.per_double_bond.to_numpy() / t.per_carbon.to_numpy()
    return dict(runs=len(t), runs_left_out_hilic=hilic, minutes_per_carbon=three(t.per_carbon.to_numpy(), 4), minutes_per_double_bond=three(t.per_double_bond.to_numpy(), 4),
                carbons_per_double_bond=three(ratio, 2), r2=three(t.r2.to_numpy(), 4), runs_where_longer_is_later=int((t.per_carbon > 0).sum()), runs_where_unsaturated_is_earlier=int((t.per_double_bond < 0).sum()),
                example=dict(study=str(g.study[0]), intercept=number(f["intercept"]), per_carbon=number(f["per_carbon"]), per_double_bond=number(f["per_double_bond"]), r2=number(f["r2"]),
                             points=[dict(member=a, c=int(b), db=int(c), rt=number(e, 3)) for a, b, c, e in zip(g.member, g.c, g.db, g.rt)]), studies=sorted(set(t.study)))


# ------------------------------------------------------------------ two series that are the same compounds
def relations(series):
    """series: {series id: (polarity, rows)}; rows: dict(run, study, member, rt, mz, accuracy). One constant mass difference between co-eluting members.

    Same polarity: one run, 0.05 min. Two polarities: one study, 0.1 min; the difference is positive minus negative m/z. At least 3 members and half of the smaller series."""
    out = []
    ids = list(series)
    for x, first in enumerate(ids):
        for second in ids[x + 1:]:
            i, j = (first, second) if series[first][0] >= series[second][0] else (second, first)
            (p, a), (q, b) = series[i], series[j]
            key, near = ("run", L.SAME_TIME) if p == q else ("study", L.SAME_TIME_STUDY)
            by = collections.defaultdict(list)
            for r in b:
                by[r[key]].append(r)
            hits = sorted(((r["mz"] - s["mz"], r["member"], s["member"], r["run"], r["study"]) for r in a for s in by.get(r[key], ()) if abs(r["rt"] - s["rt"]) <= near and abs(r["mz"] - s["mz"]) > 0.01))
            best, e = [], 0
            for k in range(len(hits)):
                e = max(e, k)
                while e < len(hits) and hits[e][0] <= hits[k][0] + L.ONE_DIFFERENCE:
                    e += 1
                if len({h[1] for h in hits[k:e]}) > len({h[1] for h in best}):
                    best = hits[k:e]
            members, smaller = {h[1] for h in best}, min(len({r["member"] for r in a}), len({r["member"] for r in b}))
            if len(members) < L.LEAST_MEMBERS or 2 * len(members) < smaller:
                continue
            d = float(np.median([h[0] for h in best]))
            tol = pair_tolerance(float(np.median([r["mz"] for r in a])), a[0]["accuracy"])
            pairs = []
            for f in chem.MAIN[p]:
                for g in chem.MAIN[q]:
                    v = chem.form_mass(f) - chem.form_mass(g) - (0 if p == q else 2 * chem.ELECTRON)
                    if abs(v - d) <= tol:
                        pairs.append([chem.form_name(f, p), chem.form_name(g, q)])
            out.append(dict(a=i, b=j, difference=round(d, 4), members=len(members), of=smaller, runs=len({h[3] for h in best}), forms=sorted(pairs), studies=sorted({h[4] for h in best})))
    return out


# ------------------------------------------------------------------ neighbours and occurrence
SUPPORT = "same class or shared substructure"


def neighbours(pairs):
    """pairs: list of dict(member, cls, kind, cosine, matched, adduct, studies), all of rule B with its conditions. One row per class of the neighbour."""
    by = collections.defaultdict(list)
    for p in pairs:
        by[(p["kind"], p["cls"])].append(p)
    out = []
    for (kind, cls), v in by.items():
        out.append(dict(compound_class=cls, kind=kind, members=sorted({p["member"] for p in v}), pairs=len(v), cosine=number(max(p["cosine"] for p in v), 3), matched_peaks=int(max(p["matched"] for p in v)),
                        pairs_with_the_same_known_adduct=sum(p["adduct"] == "same" for p in v), supports=SUPPORT, studies=sorted({s for p in v for s in p["studies"]})))
    return sorted(out, key=lambda x: (-len(x["members"]), -x["pairs"], x["kind"], x["compound_class"]))


def count_words(rows, key):
    """[{name, studies}]: in how many studies the word stands."""
    by = collections.defaultdict(set)
    for r in rows:
        for w in r[key] if isinstance(r[key], (list, tuple)) else [r[key]]:
            if w:
                by[str(w)].add(r["study"])
    return [dict(name=k, studies=len(v)) for k, v in sorted(by.items(), key=lambda x: (-len(x[1]), x[0]))]


def energies(rows):
    """[{name, spectra, studies}]; 'not known' where no energy was read."""
    n, st = collections.Counter(), collections.defaultdict(set)
    for r in rows:
        k = r["energy"] or "not known"
        n[k] += 1
        st[k].add(r["study"])
    return [dict(name=k, spectra=v, studies=len(st[k])) for k, v in sorted(n.items(), key=lambda x: (-x[1], x[0]))]
