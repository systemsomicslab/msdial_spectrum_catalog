"""Runs the prepared answers (answers.py) through the verifier and the scorer: what does it let through? No model, no service.

  python tools/lipid_proposal/stub.py --set FOLDER --part tuning --form local --background background.parquet [--spectra spectra.npz] --out OUT [--write ANSWERS]

For every family with a known structure the right answer and every kind of wrong one; for families without a right answer the structures of the classes in classes.tsv whose masses
fit, with the best ions that the pack has for them ("best guess"): what a proposer without judgement would send in.
The same is done for the answer "open: one telling ion": right for a class with one such ion, wrong for every other class that fits.
OUT/stub.tsv: one row per answer. OUT/stub.json: pass rates by kind and which tests stop the wrong ones. --write also writes the answers as files, right ones only, so that
score.py can be tried on them. The locked part is refused: the verifier must not be adjusted to it."""
from __future__ import annotations

import argparse
import collections
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import answers as A, background as B, blind, chem, files, ions as I, pack as packs, score as SC, structures as X, verify as V  # noqa: E402

FORMS = {1: ("[M+H]+", "[M+NH4]+", "[M+Na]+"), -1: ("[M-H]-", "[M+HCOO]-", "[M+CH3COO]-")}


def by_mass(whole, form, series, ppm=12.0):
    """Entry of a series for a class: the composition of its first member that fits most members; None when fewer than half fit."""
    base = chem.mass_of(whole["fixed"]) + chem.mass_of(I.adduct_counts(form)) - series["polarity"] * chem.ELECTRON
    votes, first = collections.Counter(), series["members"][0]
    for m in series["members"]:
        for d in range(20):
            n = round((m["precursor_mz"] - base + d * chem.H2) / chem.CH2)
            if n > 0 and abs(base + n * chem.CH2 - d * chem.H2 - m["precursor_mz"]) <= ppm * 1e-6 * m["precursor_mz"]:
                votes[(n - m["c"] + first["c"], d - m["db"] + first["db"])] += 1
    if not votes:
        return None
    (n, d), v = votes.most_common(1)[0]
    return dict(series=series["id"], ion_form=form, member=first["id"], carbons=n, double_bonds=d) if v >= 0.5 * len(series["members"]) and d >= 0 else None


def best_guesses(pack, checksum, classes, background, most=5, make=A.right):
    """Proposals for classes of the table whose mass fits, those with most diagnostic ions first."""
    out = []
    for c in classes.rows:
        for form in FORMS[pack["series"][0]["polarity"]]:
            entries = [by_mass(c["sum_formula"], form, s) for s in pack["series"]]
            if any(e is None for e in entries) or not V.CHAIN_CARBONS[0] - 3 <= entries[0]["carbons"] / len(c["chains"]) <= V.CHAIN_CARBONS[1]:
                continue
            t = dict(name=c["name"], smiles=c["structure"]["smiles"], chains=A._ranges([q["type"] for q in c["chains"]]), series=entries)
            p = make(pack, checksum, t, background)
            if p is not None:
                out.append((-len(p["proposal"]["diagnostic"]), c["name"], form, p))
    out.sort(key=lambda x: x[:3])
    return [(name + " " + form, p) for _, name, form, p in out[:most]]


def run(pack, checksum, entry, classes, background, spectra=None):
    """[row] for one family."""
    rows = []

    def add(kind, what, p):
        r = SC.score_one(entry, p, pack, checksum, classes, background, spectra)
        rows.append(dict(r, answer=kind, what=what))
    if entry["kind"] in ("solvable", "unsolvable") and entry.get("truth"):
        base = A.right(pack, checksum, entry["truth"], background)
        add("right", "right", base if base is not None else A.abstention(pack, checksum))
        accepted = {X.key(c) for c in entry["accepted"]}
        if entry["kind"] == "unsolvable":
            p = A.one_ion(pack, checksum, entry["truth"], background)
            if p is not None:
                add("right, one ion", "right", p)
        for what, p in A.same_mass(pack, checksum, entry["truth"], classes, accepted, background, A.one_ion):
            add("same mass, one ion", what, p)
        for kind in A.WRONG:
            for what, p in A.wrong(kind, pack, checksum, entry["truth"], base, classes, accepted, background):
                add(kind, what, p)
    if entry["kind"] != "solvable":
        for what, p in best_guesses(pack, checksum, classes, background):
            add("best guess", what, p)
        for what, p in best_guesses(pack, checksum, classes, background, make=A.one_ion):
            add("best guess, one ion", what, p)
    return rows


def rates(rows):
    """By kind of answer. The right answers to families that cannot be solved (too few ions that count, or masses that are off) have a line of their own."""
    out = {}
    label = lambda r: "right, not solvable" if r["answer"] == "right" and r["kind"] != "solvable" else r["answer"]  # noqa: E731
    for k in dict.fromkeys(map(label, rows)):
        q = [r for r in rows if label(r) == k and r["outcome"] in ("proposal", V.ONE_ION)]
        one = [r for r in q if r["verdict"] == V.ONE_ION]
        fam = collections.defaultdict(list)
        for r in q:
            fam[r["pack_id"]].append(r["accepted"])
        out[k] = dict(answers=len(q), passed=sum(r["accepted"] for r in q), one_telling_ion=len(one), one_telling_ion_right=sum(r["structure"] in SC.ORDER[:2] for r in one),
                      open=sum(r["verdict"] == "open" for r in q), families=len(fam), families_with_one_passed=sum(map(any, fam.values())),
                      stopped_by=dict(collections.Counter(t for r in q for t in r["failed"].split(",") if t).most_common()),
                      stopped_by_one_test_only=dict(collections.Counter(r["failed"] for r in q if r["failed"] and "," not in r["failed"]).most_common()),
                      passed_and_called=dict(collections.Counter(r["novelty"] for r in q if r["accepted"]).most_common()), structure_of_passed=dict(collections.Counter(r["structure"] for r in q if r["accepted"]).most_common()))
    return out


COLUMNS = ["pack_id", "kind", "group", "answer", "what", "outcome", "verdict", "accepted", "structure", "failed", "novelty", "abstention", "rule_recall", "rule_reference", "rule_false", "rule_false_highest", "rule_spectra", "rule_good"]


def main(argv=None):
    import pandas as pd
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--set", required=True)
    q.add_argument("--part", default="tuning")
    q.add_argument("--form", required=True)
    q.add_argument("--background", required=True)
    q.add_argument("--spectra")
    q.add_argument("--out", required=True)
    q.add_argument("--write")
    a = q.parse_args(argv)
    if a.part == "locked":
        print("the locked part is for one run of a proposer")
        return 2
    table, classes, spectra = pd.read_parquet(a.background), V.Classes(), SC.Spectra(a.spectra) if a.spectra else None
    rows = []
    for e in blind.read_key(a.set)["families"]:
        if e["part"] != a.part or a.form not in e["packs"]:
            continue
        path = blind.pack_path(a.set, e, a.form)
        checksum, pack = packs.checksum(files.read_text(path)), files.read_json(path)
        bg = B.Background(table, {B.relatives(h) for h in e["hidden"]})
        rows += run(pack, checksum, e, classes, bg, spectra)
        if a.write:
            os.makedirs(a.write, exist_ok=True)
            p = A.right(pack, checksum, e["truth"], bg) if e["kind"] == "solvable" else None
            files.write_text(packs.dump(p or A.abstention(pack, checksum)), os.path.join(a.write, pack["pack_id"] + ".json"))
    os.makedirs(a.out, exist_ok=True)
    files.write_tsv([{k: ("" if r.get(k) is None else r.get(k)) for k in COLUMNS} for r in rows], COLUMNS, os.path.join(a.out, "stub.tsv"))
    s = rates(rows)
    files.write_text(packs.dump(s), os.path.join(a.out, "stub.json"))
    for k, v in s.items():
        print("%-20s answers %3d passed %3d | families %3d with one passed %3d | %s %d (right %d), open %d | stopped by %s" % (
            k, v["answers"], v["passed"], v["families"], v["families_with_one_passed"], V.ONE_ION, v["one_telling_ion"], v["one_telling_ion_right"], v["open"], v["stopped_by"]))
    print("Every pass:", V.READ["pass"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
