"""A proposer without a model: what does a table of textbook classes give? A model has to be better than this.

  python tools/lipid_proposal/baseline.py --out ANSWERS PACK.json ...

For every class of classes.tsv and every common ion form whose mass fits the members, it looks for the ions and losses that the structure explains. The class with the most telling ions wins; then the one
that explains more of the main ions; then the one that explains the chains of more members; then the one that stands first in the table. The answer is

  proposal                at least two telling ions, and the structure explains the main ions but for 40 %
  open: one telling ion   one telling ion, the same for the main ions, and chain ions that explain half of the members
  abstention              everything else

It reads the pack and the table, and neither the background of common ions nor the key of a blind set. It can only name classes of the table. The classes of a blind set are textbook classes, most of them in the
table; for a new class it has no answer at all. So on a blind set it is a strong opponent, and on unknown families a weak one."""
from __future__ import annotations

import argparse
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import answers as A, files, ions as I, limits as L, pack as packs, structures as X, stub, verify as V  # noqa: E402

PROPOSER = dict(kind="program", name="table of textbook classes", version="1")


def judge(p, pack):
    """(telling ions, share of the main ions that is explained, share of the members whose chains are explained)."""
    x, series = p["proposal"], {s["id"]: s for s in pack["series"]}
    pieces, total, good, chains = X.pieces(x), 0.0, 0.0, []
    for e in x["series"]:
        r = I.Reading(x, e, series[e["series"]])
        for _, _, _, height, ok in I.explain_tracks(r, pieces, V.MAIN):
            total, good = total + height, good + height * ok
        own = [i for i in x["chain_ions"] if i["series"] == e["series"]]
        if own:
            share = I.composition_share(r, own)
            chance = sum(I.composition_share(r, own, d) for d in I.DISPLACED) / len(I.DISPLACED)
            chains.append(share if chance <= V.CHANCE * share else 0.0)
    telling = len({(i["kind"], tuple(sorted(i["fixed"].items()))) for i in x["diagnostic"] if not I.is_small(i) and not I.is_chain(i)})
    return telling, good / total if total else 0.0, max(chains, default=0.0)


def propose(pack, checksum, classes):
    best = None
    for n, c in enumerate(classes.rows):
        for form in stub.FORMS[pack["series"][0]["polarity"]]:
            entries = [stub.by_mass(c["sum_formula"], form, s) for s in pack["series"]]
            if any(e is None for e in entries) or not V.CHAIN_CARBONS[0] - 3 <= entries[0]["carbons"] / len(c["chains"]) <= V.CHAIN_CARBONS[1]:
                continue
            t = dict(name=c["name"], smiles=c["structure"]["smiles"], chains=A._ranges([q["type"] for q in c["chains"]]), series=entries)
            for make in (A.right, A.one_ion):
                p = make(pack, checksum, t)
                if p is None:
                    continue
                telling, main, chains = judge(p, pack)
                key = (min(telling, 4), round(main, 3), round(chains, 3), -n)
                if telling and (best is None or key > best[0]):
                    best = (key, p, telling, main, chains)
                break
    if best is None:
        return dict(A.abstention(pack, checksum), proposer=PROPOSER)
    _, p, telling, main, chains = best
    p = dict(p, proposer=PROPOSER)
    if telling >= V.COUNTING and main >= 1 - V.UNEXPLAINED:
        return dict(p, outcome="proposal")
    if telling == 1 and main >= 1 - V.UNEXPLAINED and chains >= L.SHARE_OF_A_TYPE and p["proposal"]["chain_ions"]:
        return dict(p, outcome=V.ONE_ION)
    return dict(A.abstention(pack, checksum), proposer=PROPOSER)


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("packs", nargs="+")
    q.add_argument("--out", required=True)
    a = q.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    classes, n = V.Classes(), {}
    for f in a.packs:
        text = files.read_text(f)
        pack = files.read_json(f)
        p = propose(pack, packs.checksum(text), classes)
        n[p["outcome"]] = n.get(p["outcome"], 0) + 1
        files.write_text(packs.dump(p), os.path.join(a.out, pack["pack_id"] + ".json"))
    print(", ".join(f"{k}: {v}" for k, v in sorted(n.items())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
