"""The blind test set: families whose answer is known, and that a proposer sees like any other family.

  python tools/lipid_proposal/blind.py check --set FOLDER               is the key unchanged, is no pack in both parts, does no pack name its class?
  python tools/lipid_proposal/blind.py open --set FOLDER --run TEXT     opens the locked part, once

A set is a folder:
  tuning/<form>/<pack id>.json   packs for work on prompts
  locked/<form>/<pack id>.json   packs for one run
  key.json                       the answers and the checksum of every pack. A proposer never gets it
  key.sha256                     checksum of the key, written with the set
  opened.json                    when, and for which run, the locked part was opened. The scorer asks for it

Kinds of families: "solvable" (the right structure explains at least two ions that count, see verify.py; ions of a series whose masses are off do not count), "unsolvable" (a lipid class, but fewer such ions), "wrong spacing" (chance
lattices), "mixture" (two classes on one lattice), "not lipid". A proposer must answer the first and abstain from the others.

A class is a right answer only when at least LEAST_BEHIND members of the pack have a measured spectrum of it. The classes of a mixture lie in the part that holds the families of these
classes, and no spectrum is in both parts. `check` asks all of this from the key.

Names, structures of the library, computed structures and links to the source data are taken out of the packs (`neutral`); lipid names of neighbours stay when they are no relatives.
Whole groups of relatives go to one part (`split`): a prompt that was tuned on one N-acyl amino acid has seen the others."""
from __future__ import annotations

import argparse
import collections
import copy
import datetime
import os
import random
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import files, guard, pack as packs  # noqa: E402

TUNING_SHARE = 1 / 3
LEAST_BEHIND = 2          # members of a pack with a measured spectrum of a class, before this class counts as a right answer
ABSTAIN = ("unsolvable", "wrong spacing", "mixture", "not lipid")


def neutral(pack):
    """The pack as a proposer gets it: without what rests on a library or leads back to the data."""
    p = copy.deepcopy(pack)
    for k in ("in_silico", "series_step"):
        p.pop(k, None)
    if "neighbours" in p:
        p["neighbours"] = [x for x in p["neighbours"] if x["kind"] == "lipid_rule"]
    for s in p["series"]:
        s["ion_form"]["given_by_msdial"] = []
        for m in s["members"]:
            m.pop("links", None)
    return p


def leaks(pack, words):
    """Texts of a pack that hold one of the words (whole words, any case)."""
    import re
    q = [re.compile(r"(?<![A-Za-z0-9])" + re.escape(w) + r"(?![A-Za-z0-9])", re.I) for w in words if w]
    return sorted({f"{at}: {t}" for at, t in guard.texts(pack) if not at.endswith("(key)") for x in q if x.search(t)})


def split(rows, seed, share=TUNING_SHARE, tries=5000):
    """rows: [(id, kind, group of relatives, or a tuple of groups for a mixture)]. {id: 'tuning' or 'locked'}. Whole groups stay together, and a mixture ties its groups
    together. Of many random ways the one is taken that comes nearest to `share` for every kind and in which no group fills a part; only kinds and groups are looked at. Families without a
    group are shared out by kind."""
    rng, groups = random.Random(seed), {}
    tied = {}

    def top(g):
        while tied.get(g, g) != g:
            g = tied[g]
        return g
    for _, _, g in rows:
        for other in g[1:] if isinstance(g, tuple) else ():
            a, b = sorted((top(g[0]), top(other)))
            tied[b] = a
    rows = [(i, k, top(g[0] if isinstance(g, tuple) else g) if g else g) for i, k, g in rows]
    for i, kind, g in rows:
        if g:
            groups.setdefault(g, []).append((i, kind))
    kinds = sorted({k for _, k, g in rows if g})
    names, best = sorted(groups), None
    count = {g: collections.Counter(k for _, k in groups[g]) for g in names}
    total = {k: sum(count[g][k] for g in names) for k in kinds}
    main = "solvable" if "solvable" in kinds else (kinds or [""])[0]
    for _ in range(tries if names else 0):
        tune = {g for g in names if rng.random() < share}
        score = sum(abs(sum(count[g][k] for g in tune) / total[k] - share) for k in kinds)
        for part in (tune, set(names) - tune):
            n = [count[g][main] for g in sorted(part)]
            score += max(n, default=0) / (sum(n) or 1)
        if best is None or score < best[0]:
            best = (score, tune)
    out = {i: "tuning" if g in best[1] else "locked" for g in names for i, _ in groups[g]}
    for kind in sorted({k for _, k, g in rows if not g}):
        own = sorted(i for i, k, g in rows if not g and k == kind)
        rng.shuffle(own)
        n = round(share * len(own))
        out.update({i: "tuning" if j < n else "locked" for j, i in enumerate(own)})
    return out


def write_key(folder, key):
    text = packs.dump(key)
    files.write_text(text, os.path.join(folder, "key.json"))
    files.write_text(packs.checksum(text) + "\n", os.path.join(folder, "key.sha256"))
    return packs.checksum(text)


def read_key(folder):
    text = files.read_text(os.path.join(folder, "key.json"))
    if packs.checksum(text) != files.read_text(os.path.join(folder, "key.sha256")).strip():
        raise ValueError("the key was changed after the set was made")
    return files.read_json(os.path.join(folder, "key.json"))


def pack_path(folder, entry, form):
    return os.path.join(folder, entry["part"], form, entry["packs"][form]["pack_id"] + ".json")


def check(folder):
    """List of what is wrong with a set."""
    out, seen, answer, where = [], {}, {}, {}
    for e in read_key(folder)["families"]:
        for form, q in e["packs"].items():
            path = pack_path(folder, e, form)
            if not os.path.isfile(path):
                out.append(f"{q['pack_id']} {form}: is missing")
                continue
            text = files.read_text(path)
            if packs.checksum(text) != q["checksum"]:
                out.append(f"{q['pack_id']} {form}: was changed")
            p = files.read_json(path)
            if p != neutral(p):
                out.append(f"{q['pack_id']} {form}: holds names of a library, computed structures or links")
            out += [f"{q['pack_id']} {form}: names its class at {x}" for x in leaks(p, e.get("words", []))]
        for g in [*e.get("groups", []), e.get("group")]:
            if g and seen.setdefault(g, e["part"]) != e["part"]:
                out.append(f"relatives in both parts: {g}")
        for c in e.get("accepted", []):
            if answer.setdefault(c, e["part"]) != e["part"]:
                out.append(f"family {e['family']}: a right answer that is one in the other part too")
        if "behind" in e and (len(e["behind"]) != len(e.get("accepted", [])) or any(n < LEAST_BEHIND for n in e["behind"])):
            out.append(f"family {e['family']}: a right answer with fewer than {LEAST_BEHIND} members behind it")
        for x in e.get("spectra", []):
            if where.setdefault(x, e["part"]) != e["part"]:
                out.append(f"family {e['family']}: a spectrum that is in the other part too")
    return out


def opened(folder):
    path = os.path.join(folder, "opened.json")
    return files.read_json(path) if os.path.isfile(path) else None


def open_locked(folder, run):
    """Writes down that the locked part is used now. A second time is refused: what follows would be no blind test."""
    was = opened(folder)
    if was:
        raise ValueError(f"the locked part was opened on {was['date']} for: {was['run']}")
    files.write_text(packs.dump(dict(date=datetime.datetime.now().isoformat(timespec="seconds"), run=run, key=files.read_text(os.path.join(folder, "key.sha256")).strip())), os.path.join(folder, "opened.json"))


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("what", choices=["check", "open"])
    q.add_argument("--set", required=True)
    q.add_argument("--run")
    a = q.parse_args(argv)
    bad = check(a.set)
    for x in bad:
        print(x)
    if a.what == "open" and not bad:
        if not a.run:
            q.error("--run says what the locked part is opened for")
        try:
            open_locked(a.set, a.run)
        except ValueError as e:
            print(e)
            return 2
        print("opened")
    elif not bad:
        print("the set is in order;", "the locked part is " + ("open" if opened(a.set) else "closed"))
    return 2 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
