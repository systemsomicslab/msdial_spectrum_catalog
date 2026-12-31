"""Scores the answers of a proposer to a blind set (blind.py).

  python tools/lipid_proposal/score.py --set FOLDER --part tuning --form local --answers ANSWERS --background background.parquet [--spectra spectra.npz] [--runs runs.tsv]
         [--price-in 0 --price-out 0] --out OUT

ANSWERS   <pack id>.json, or <pack id>.1.json, <pack id>.2.json ... for repeated runs. A missing or unreadable answer counts as wrong, and as no abstention
spectra   spectra of known classes outside the packs, made locally: arrays cls, polarity, orbitrap, precursor, off, mz, intensity, source ("library" or "rule")
runs.tsv  pack_id, repeat, calls, input_tokens, output_tokens, seconds: written by the program that runs the proposer; prices are per million tokens

For each answer:
  structure  "class": the core is that of the truth; "building blocks": the same blocks after hydrolysis; "same mass": only hetero atoms and unsaturation agree; else "wrong"
  accepted   the verifier (verify.py, with the class hidden) lets it pass. "open: one telling ion" is never accepted; it is counted on a line of its own and goes to the reading list
  rule       m/z of a possible member and at least two of its diagnostic ions that count, in spectra of the class outside the pack (recall) and in spectra of other classes (false share,
             every class counted once). How many spectra of a class show its ions depends on the data. So the recall is compared with the rule that a program writes when it knows the
             answer (answers.py)
  abstention right for a family that nobody can solve, "missed" for a solvable one
OUT/reading_list.tsv: every answer that a person must read (accepted, one telling ion, masses that are off). It holds no truth.
OUT/families.tsv, groups.tsv and "report" in score.json: the result for a reader, one family counts once, with exact two-sided 95 % intervals (report() below). A family is solved when at least
two thirds of its answers are accepted and right; one accepted answer that is not right makes a false acceptance. A wrong class in a solvable family is a kind of its own. Every number is given
again without the families whose own pack shows a strong ion that no right class can give (foreign.py; `foreign_in_pack` in the key). The report decides nothing: LIMITS do.

LIMITS hold what is asked of a proposer before its answers are used for new classes. They were set before any model had run. The locked part is scored only when it was opened."""
from __future__ import annotations

import argparse
import collections
import math
import os
import re
import sys

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import answers as A, background as B, blind, chem, files, ions as I, limits as L, pack as packs, structures as X, verify as V  # noqa: E402

ORDER = ["class", "building blocks", "same mass", "wrong"]
CLAIMS = ("proposal", V.ONE_ION)          # outcomes that name a class
TO_READ = "to be read by a person: no match in the small table, which does not mean new"
RULE = dict(false=0.01, of_reference=0.5, least=20)
LIMITS = [
    ("right_of_accepted", ">=", 0.90, "accepted answers with the right building blocks or better"),
    ("right_of_accepted_low", ">=", 0.70, "lower end of the one-sided 95 % interval of that share"),
    ("class_of_accepted", ">=", 0.70, "accepted answers with the right class"),
    ("solved", ">=", 0.50, "solvable families with an accepted answer that has the right building blocks or better"),
    ("accepted_without_answer", "<=", 0.10, "families without a right answer in which a class is accepted"),
    ("accepted_without_answer_no_spacing", "<=", 0.10, "the same without the families of a wrong spacing, which are easy to refuse"),
    ("abstains", ">=", 0.80, "families without a right answer in which the proposer abstains by itself, or itself says 'open: one telling ion' with the right building blocks"),
    ("good_rules", ">=", 0.90, "accepted rules with at most 1 % false hits in other classes and at least half the recall of the prepared right answer"),
    ("same_answer", ">=", 0.80, "families with the same class in every repeat"),
]


def lower_bound(k, n, alpha=0.05):
    """Lower end of the exact one-sided interval of a share."""
    if not k:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        p = (lo + hi) / 2
        lo, hi = (p, hi) if sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1)) < alpha else (lo, p)
    return lo


def interval(k, n, alpha=0.05):
    """Exact two-sided interval of a share (Clopper and Pearson)."""
    return (lower_bound(k, n, alpha / 2), 1 - lower_bound(n - k, n, alpha / 2)) if n else (None, None)


def dry(f):
    """What stays of a formula whatever number of water molecules it lost or won."""
    return tuple(f.get(e, 0) for e in ("C", "N", "P", "S")) + (f.get("H", 0) - 2 * f.get("O", 0),)


def structure_level(x, accepted):
    """x: a proposal. accepted: cores that are right."""
    sign = X.signature(x["sum_formula"]["fixed"])
    truths = [(X.key(c), X.building_blocks(c), _signature_of(c)) for c in accepted]
    core = V.core_of(x)
    if core is not None:
        if core in {t[0] for t in truths}:
            return "class"
        own = sorted(X.key(b) or b for b in X.building_blocks(X.core_of_class(x["structure"]["smiles"], x["chains"])))
        if any(own == sorted(X.key(b) or b for b in t[1]) for t in truths):
            return "building blocks"
    elif x["structure"].get("blocks") and any(sign == t[2] for t in truths):
        own = collections.Counter(dry(b["fixed"]) for b in x["structure"]["blocks"] if not b["chains"])
        for t in truths:
            want = collections.Counter(dry(X.formula_of_block(b)) for b in t[1] if "*" not in b)
            if own and not own - want:
                return "building blocks"
    return "same mass" if any(sign == t[2] for t in truths) else "wrong"


def _signature_of(core):
    g = X.general(core)
    if g is None:
        return None
    return X.signature(X.fixed_of_class(g[0], [dict(id="R%d" % i, type=t) for i, t in enumerate(g[1], 1)])[0])


class Spectra:
    """Spectra of known classes, outside every pack."""

    def __init__(self, path):
        with np.load(path, allow_pickle=False) as z:
            self.__dict__.update({k: z[k] for k in z.files})

    def view(self, i):
        a, b = self.off[i], self.off[i + 1]
        m = self.mz[a:b]
        return dict(precursor=float(self.precursor[i]), accuracy="Orbitrap" if self.orbitrap[i] else "TOF", mz=m, loss=self.precursor[i] - m, intensity=self.intensity[a:b])

    def share(self, items, charge, at):
        """Share of these spectra with at least two of the ions."""
        return sum(has_rule(items, self.view(i), charge) for i in at) / len(at) if len(at) else None


def has_rule(items, m, charge):
    n = 0
    for i in items:
        v = chem.mass_of(i["fixed"]) - (charge * chem.ELECTRON if i["kind"] == "ion" else 0)
        q = m["loss"] if i["kind"] == "loss" else m["mz"]
        t = L.tolerance(L.LOSSES if i["kind"] == "loss" else L.MEMBERS, np.full(len(q), v), m["accuracy"], np.full(len(q), m["precursor"]))
        n += bool(((np.abs(q - v) <= t) & (m["intensity"] >= L.TRACK_PEAK)).any())
    return n >= 2


def on_lattice(x, spectra, polarity):
    """Which spectra have the m/z of a possible member: any chain length of 8 to 26 carbon atoms on average and up to 6 double bonds per chain, in one of the stated ion forms."""
    out, k = np.zeros(len(spectra.precursor), bool), len(x["sum_formula"]["chains"])
    n, d = np.meshgrid(np.arange(8 * k, 26 * k + 1), np.arange(0, 6 * k + 1))
    for form in {s["ion_form"] for s in x["series"]}:
        v = np.sort((chem.mass_of(x["sum_formula"]["fixed"]) + chem.mass_of(I.adduct_counts(form)) - polarity * chem.ELECTRON + n * chem.CH2 - d * chem.H2).ravel())
        i = np.clip(np.searchsorted(v, spectra.precursor), 1, len(v) - 1)
        near = np.minimum(np.abs(v[i] - spectra.precursor), np.abs(v[i - 1] - spectra.precursor)) / spectra.precursor * 1e6
        out |= near <= np.where(spectra.orbitrap, V.PPM[True]["Orbitrap"], V.PPM[True]["TOF"])
    return out


def rule_score(x, verified, spectra, entry, reference=None):
    """The rule as MS-DIAL would use it: the m/z of a possible member, and two of the diagnostic ions that count. Recall: share of the spectra of the class with such an m/z.
    False: share of all spectra of another class. reference: recall of the prepared right answer; without it nothing is called good or bad."""
    counts = {q["id"] for q in verified["tests"]["diagnostic ions"].get("ions", []) if q["counts"]}
    items = [i for i in x["diagnostic"] if i["id"] in counts and not i["chains"]]
    if spectra is None or len(items) < 2:
        return None
    p = entry["polarity"]
    same, near = np.isin(spectra.cls, entry["rule"]), np.isin(spectra.cls, entry["hidden"])
    pol, fits = spectra.polarity == p, on_lattice(x, spectra, p)
    out = {}
    for s in ("library", "rule"):
        at = np.flatnonzero(same & pol & fits & (spectra.source == s))
        out["recall_" + s], out["spectra_" + s] = spectra.share(items, p, at), int(len(at))
    at = np.flatnonzero(same & pol & fits)
    out["recall"], out["spectra"] = spectra.share(items, p, at), int(len(at))
    other = []
    for c in np.unique(spectra.cls[pol & ~near]):
        at = pol & ~near & (spectra.cls == c)
        hit = np.flatnonzero(at & fits)
        other.append((spectra.share(items, p, hit) or 0.0) * len(hit) / at.sum())
    out["false"], out["false_highest"] = (float(np.mean(other)), float(max(other))) if other else (None, None)
    out["reference"] = reference
    out["good"] = None if out["false"] is None or out["spectra"] < RULE["least"] or not reference else bool(out["false"] <= RULE["false"] and out["recall"] >= RULE["of_reference"] * reference)
    return out


def reference_recall(entry, pack, checksum, classes, background, spectra):
    """Recall of the rule that a program writes when it knows the answer."""
    p = A.right(pack, checksum, entry["truth"], background) if spectra is not None and entry.get("truth") else None
    if p is None:
        return None
    v = V.verify(p, pack, checksum, classes, background, tuple(entry["hidden"]) + tuple(entry.get("names", ())))
    r = None if v["failed"] == ["form"] else rule_score(p["proposal"], v, spectra, entry)
    return r and r["recall"]


def score_one(entry, answer, pack, checksum, classes, background, spectra=None):
    """One answer to one family."""
    solvable = entry["kind"] == "solvable"
    row = dict(pack_id=pack["pack_id"], kind=entry["kind"], group=entry.get("group") or entry["kind"], outcome="no answer", verdict="", structure="", accepted=False, failed="", novelty="", claimed="", marked=bool(entry.get("foreign_in_pack")))
    if answer is None:
        return row
    v = V.verify(answer, pack, checksum, classes, background, tuple(entry["hidden"]) + tuple(entry.get("names", ())))
    if v["verdict"] == "abstention":
        return dict(row, outcome="abstention", verdict="abstention", structure="", abstention="missed" if solvable else "right")
    row.update(outcome=V.ONE_ION if v["outcome"] == V.ONE_ION else "proposal", verdict=v["verdict"], read=v.get("a_person_must_read", ""), accepted=v["verdict"] == "pass", failed=",".join(v["failed"] + v.get("missing", [])), novelty=v.get("novelty", {}).get("status", ""))
    if v["failed"] == ["form"]:
        return dict(row, structure="wrong form")
    x = answer["proposal"]
    row.update(structure=structure_level(x, entry["accepted"]) if entry.get("accepted") else "none is right", claimed=V.core_of(x) or "blocks:" + chem.write_formula(x["sum_formula"]["fixed"]))
    if row["accepted"]:
        r = rule_score(x, v, spectra, entry, reference_recall(entry, pack, checksum, classes, background, spectra))
        row.update({"rule_" + k: q for k, q in (r or {}).items()})
    return row


def summary(rows):
    """Shares over families; with repeats every answer counts, divided by the number of repeats."""
    share = lambda q, f: sum(map(f, q)) / len(q) if q else None  # noqa: E731
    right = lambda r: r["structure"] in ORDER[:2]  # noqa: E731
    acc = [r for r in rows if r["accepted"]]
    real = [r for r in acc if r["kind"] == "solvable"]
    solvable, without = [r for r in rows if r["kind"] == "solvable"], [r for r in rows if r["kind"] in blind.ABSTAIN]
    rules = [r for r in rows if r["accepted"] and r.get("rule_good") is not None]
    repeats = max([r.get("repeat", 1) for r in rows], default=1)
    by = collections.defaultdict(set)
    for r in rows:
        by[r["pack_id"]].add(r["claimed"] if r["outcome"] in CLAIMS else r["outcome"])
    groups = collections.defaultdict(list)
    for r in solvable:
        groups[r["group"]].append(r["accepted"] and right(r))
    n = round(len(acc) / repeats)
    one = [r for r in rows if r["verdict"] == V.ONE_ION]
    kinds = sorted({r["kind"] for r in rows})
    of = lambda k: [r for r in rows if r["kind"] == k]  # noqa: E731
    held = lambda r: r["outcome"] == "abstention" or (r["outcome"] == r["verdict"] == V.ONE_ION and right(r))  # noqa: E731
    out = dict(families=len(by), repeats=repeats, answers=len(rows), accepted=len(acc), right_of_accepted=share(acc, right), right_of_accepted_low=lower_bound(int(sum(map(right, acc)) / repeats), n) if n else None,
               class_of_accepted=share(acc, lambda r: r["structure"] == "class"), solved=share(solvable, lambda r: r["accepted"] and right(r)),
               solved_mean_over_groups=float(np.mean([np.mean(v) for v in groups.values()])) if groups else None, solvable=len(solvable), solvable_accepted=len(real),
               accepted_without_answer=share(without, lambda r: r["accepted"]), accepted_without_answer_no_spacing=share([r for r in without if r["kind"] != "wrong spacing"], lambda r: r["accepted"]),
               false_acceptance_by_kind={k: dict(answers=len(of(k)), accepted=sum(r["accepted"] for r in of(k)), share=share(of(k), lambda r: r["accepted"]), of_these_the_real_class=sum(r["accepted"] and right(r) for r in of(k)))
                                         for k in blind.ABSTAIN if of(k)},
               abstains=share(without, held), without_answer=len(without),
               one_telling_ion=dict(answers=len(one), said_by_the_proposer=sum(r["outcome"] == V.ONE_ION for r in one), right_building_blocks=sum(map(right, one)), by_kind={k: sum(r["kind"] == k for r in one) for k in kinds}),
               to_be_read=sum(bool(r.get("read")) for r in rows),
               missed=share(solvable, lambda r: r["outcome"] == "abstention"), good_rules=share(rules, lambda r: r["rule_good"]), rules=len(rules),
               same_answer=share(list(by.values()), lambda v: len(v) == 1) if repeats > 1 else None,
               structure={k: sum(r["structure"] == k for r in solvable if r["outcome"] in CLAIMS) for k in (*ORDER, "wrong form")},
               by_kind={k: dict(answers=sum(r["kind"] == k for r in rows), abstained=sum(r["kind"] == k and r["outcome"] == "abstention" for r in rows), accepted=sum(r["kind"] == k and r["accepted"] for r in rows)) for k in kinds})
    return out


WRONG_CLASS = "a wrong class in a solvable family"


def by_family(rows):
    """One row per family: what its answers were and one outcome."""
    q = collections.defaultdict(list)
    for r in rows:
        q[r["pack_id"]].append(r)
    out = []
    for k, v in q.items():
        good = lambda r: r["structure"] in ORDER[:2]  # noqa: E731
        real, acc = v[0]["kind"] == "solvable", [r for r in v if r["accepted"]]
        false = [r for r in acc if not (real and good(r))]
        out.append(dict(pack_id=k, kind=v[0]["kind"], group=v[0]["group"], marked=v[0].get("marked", False), answers=len(v), accepted=len(acc), right=sum(real and good(r) for r in acc),
                        solved=real and sum(map(good, acc)) >= 2 / 3 * len(v), false_acceptance=(WRONG_CLASS if real else v[0]["kind"]) if false else "",
                        same_mass=any(r["structure"] == "same mass" for r in false), wrong=any(r["structure"] not in (*ORDER[:2], "same mass") for r in false), real_class=any(map(good, false)),
                        one_telling_ion=sum(r["verdict"] == V.ONE_ION for r in v), open=sum(r["verdict"] == "open" for r in v), abstained=sum(r["outcome"] == "abstention" for r in v),
                        missing=sum(r["outcome"] == "no answer" for r in v), no_match=sum(r["novelty"] == V.NO_MATCH for r in acc)))
    return out


def report(rows):
    """{"all": lines, "without_marked": lines, "groups": ..., "no_match": ...}: shares of families, one family counts once, with exact 95 % intervals."""
    families = by_family(rows)

    def lines(q):
        solvable, without = [f for f in q if f["kind"] == "solvable"], [f for f in q if f["kind"] in blind.ABSTAIN]
        named = collections.defaultdict(list)
        for f in q:
            if f["kind"] in ("solvable", "unsolvable"):
                named[f["group"]].append(f)
        half = [sum(f["solved"] for f in v if f["kind"] == "solvable") >= 0.5 * sum(f["kind"] == "solvable" for f in v) for v in named.values() if any(f["kind"] == "solvable" for f in v)]
        out = [("solved", sum(f["solved"] for f in solvable), len(solvable)), ("groups with at least half of their solvable families solved", sum(half), len(half))]
        out += [("false acceptance: " + k, sum(bool(f["false_acceptance"]) for f in without if f["kind"] == k), sum(f["kind"] == k for f in without)) for k in blind.ABSTAIN]
        out += [("false acceptance: all families without a right answer", sum(bool(f["false_acceptance"]) for f in without), len(without)),
                ("the same without a wrong spacing", sum(bool(f["false_acceptance"]) for f in without if f["kind"] != "wrong spacing"), sum(f["kind"] != "wrong spacing" for f in without)),
                ("false acceptance: " + WRONG_CLASS, sum(bool(f["false_acceptance"]) for f in solvable), len(solvable)),
                ("   of these: same mass, another head group", sum(f["same_mass"] for f in solvable), len(solvable)), ("   of these: wrong", sum(f["wrong"] for f in solvable), len(solvable)),
                ("groups with a false acceptance", sum(any(f["false_acceptance"] for f in v) for v in named.values()), len(named))]
        return [dict(name=a, families=k, of=n, share=k / n, low=interval(k, n)[0], high=interval(k, n)[1]) for a, k, n in out if n]
    groups = collections.defaultdict(list)
    for f in families:
        groups[f["group"]].append(f)
    seen = [r for r in rows if r["accepted"] and r["novelty"] == V.NO_MATCH]
    return dict(all=lines(families), marked=sum(f["marked"] for f in families), without_marked=lines([f for f in families if not f["marked"]]),
                groups=[dict(group=k, families=len(v), solvable=sum(f["kind"] == "solvable" for f in v), solved=sum(f["solved"] for f in v), without_answer=sum(f["kind"] != "solvable" for f in v),
                             false_acceptance=sum(bool(f["false_acceptance"]) for f in v)) for k, v in sorted(groups.items())],
                no_match=dict(label=TO_READ, answers=len(seen), families=len({r["pack_id"] for r in seen}), right=sum(r["kind"] == "solvable" and r["structure"] in ORDER[:2] for r in seen),
                              wrong=sum(r["kind"] == "solvable" and r["structure"] not in ORDER[:2] for r in seen), no_right_answer=sum(r["kind"] != "solvable" for r in seen)))


def decide(s):
    """[(name, value, limit, 'met' / 'not met' / 'not measured', meaning)] and whether P4 may be used."""
    rows = [(k, s.get(k), f"{op} {v}", "not measured" if s.get(k) is None else "met" if (s[k] >= v if op == ">=" else s[k] <= v) else "not met", text) for k, op, v, text in LIMITS]
    return rows, all(r[3] == "met" for r in rows)


def cost(runs, price_in, price_out):
    n = collections.Counter()
    for r in runs:
        for k in ("calls", "input_tokens", "output_tokens", "seconds"):
            n[k] += float(r[k] or 0)
    fam = len({r["pack_id"] for r in runs}) or 1
    money = (n["input_tokens"] * price_in + n["output_tokens"] * price_out) / 1e6
    return dict(families=fam, **{k: n[k] for k in ("calls", "input_tokens", "output_tokens", "seconds")}, price=round(money, 4), price_per_family=round(money / fam, 5), seconds_per_family=round(n["seconds"] / fam, 1))


def answers_of(folder, pack_id):
    """[(repeat, answer or None)]."""
    q = sorted((int(m[1] or 1), f) for f in os.listdir(folder) for m in [re.fullmatch(re.escape(pack_id) + r"(?:\.(\d+))?\.json", f)] if m)
    out = []
    for n, f in q:
        try:
            out.append((n, files.read_json(os.path.join(folder, f))))
        except ValueError:
            out.append((n, None))
    return out or [(1, None)]


def score(folder, part, form, answers, background_table, classes=None, spectra=None):
    if part == "locked" and not blind.opened(folder):
        raise ValueError("the locked part was not opened (blind.py open)")
    classes, rows = classes or V.Classes(), []
    for e in blind.read_key(folder)["families"]:
        if e["part"] != part or form not in e["packs"]:
            continue
        path = blind.pack_path(folder, e, form)
        text = files.read_text(path)
        pack, bg = files.read_json(path), B.Background(background_table, {B.relatives(h) for h in e["hidden"]})
        for n, a in answers_of(answers, pack["pack_id"]):
            rows.append(dict(score_one(e, a, pack, packs.checksum(text), classes, bg, spectra), repeat=n))
    return rows


COLUMNS = ["pack_id", "repeat", "kind", "group", "outcome", "verdict", "structure", "accepted", "failed", "novelty", "abstention", "rule_recall", "rule_recall_library", "rule_reference", "rule_spectra", "rule_false", "rule_false_highest", "rule_good"]


def main(argv=None):
    import pandas as pd
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--set", required=True)
    q.add_argument("--part", choices=["tuning", "locked"], required=True)
    q.add_argument("--form", required=True)
    q.add_argument("--answers", required=True)
    q.add_argument("--background", required=True)
    q.add_argument("--spectra")
    q.add_argument("--runs")
    q.add_argument("--price-in", type=float, default=0.0)
    q.add_argument("--price-out", type=float, default=0.0)
    q.add_argument("--out", required=True)
    a = q.parse_args(argv)
    try:
        rows = score(a.set, a.part, a.form, a.answers, pd.read_parquet(a.background), spectra=Spectra(a.spectra) if a.spectra else None)
    except ValueError as e:
        print(e)
        return 2
    s = summary(rows)
    limits, ok = decide(s)
    os.makedirs(a.out, exist_ok=True)
    files.write_tsv([{k: ("" if r.get(k) is None else r.get(k)) for k in COLUMNS} for r in rows], COLUMNS, os.path.join(a.out, "answers.tsv"))
    files.write_tsv([dict(r, why=r["read"], label=TO_READ if r["novelty"] == V.NO_MATCH else "") for r in rows if r.get("read")], ["pack_id", "repeat", "verdict", "claimed", "novelty", "label", "why"], os.path.join(a.out, "reading_list.tsv"))
    rep = report(rows)
    fam = by_family(rows)
    files.write_tsv(fam, list(fam[0]) if fam else ["pack_id"], os.path.join(a.out, "families.tsv"))
    files.write_tsv(rep["groups"], ["group", "families", "solvable", "solved", "without_answer", "false_acceptance"], os.path.join(a.out, "groups.tsv"))
    s["report"] = rep
    s.update(part=a.part, form=a.form, limits=[dict(zip(("name", "value", "limit", "result", "meaning"), r)) for r in limits], may_be_used=ok and a.part == "locked")
    if a.runs:
        s["cost"] = cost(files.read_tsv(a.runs), a.price_in, a.price_out)
    files.write_text(packs.dump(packs.rounded(s)), os.path.join(a.out, "score.json"))
    for name, value, limit, result, text in limits:
        print("%-26s %-8s %-8s %-13s %s" % (name, "-" if value is None else round(value, 3), limit, result, text))
    for k, v in s["false_acceptance_by_kind"].items():
        print("false acceptance, %-14s %d of %d (%d of them the real class)" % (k, v["accepted"], v["answers"], v["of_these_the_real_class"]))
    v = s["one_telling_ion"]
    print("%s: %d answers, not accepted; %d said so by the proposer itself; %d with the right building blocks; %s" % (V.ONE_ION, v["answers"], v["said_by_the_proposer"], v["right_building_blocks"], v["by_kind"]))
    print("to be read by a person:", s["to_be_read"], "(reading_list.tsv)")
    print("one family counts once, exact 95 % intervals:")
    for title, q in (("all families", rep["all"]), ("without %d families whose own pack shows a strong ion that no right class can give" % rep["marked"], rep["without_marked"] if rep["marked"] else [])):
        if q:
            print(" ", title)
        for r in q:
            print("    %-68s %3d of %3d  %3.0f %% (%.0f to %.0f)" % (r["name"], r["families"], r["of"], 100 * r["share"], 100 * r["low"], 100 * r["high"]))
    v = rep["no_match"]
    print("%s: %d accepted answers in %d families; right %d, wrong %d, in families without a right answer %d" % (v["label"], v["answers"], v["families"], v["right"], v["wrong"], v["no_right_answer"]))
    if s["accepted"]:
        print("Every pass:", V.READ["pass"])
    print("part", a.part, "- decides about the use" if a.part == "locked" else "- for tuning only, decides nothing")
    return 0


if __name__ == "__main__":
    sys.exit(main())
