"""Prepared answers for families whose class is known: a stub in place of a proposer, to test the verifier and the scorer. No model, no service.

`right` writes the correct proposal from the structure of the class: it picks from the pack the ions that the structure explains. The wrong ones are made from it:

  same mass         another known class with the same sum formula (PE with three more carbon atoms for PC)
  moved chain       the right ions on a structure in which one acyl group sits elsewhere: an isomer
  head taken over   the right diagnostic ions on a backbone of another class; the sum formula is wrong
  other elements    another formula for the head group whose mass fits the measured ion as well; only building blocks are given
  invented ion      the right proposal with one ion that the structure could give and no spectrum shows
  only invented     two such ions and nothing else
  wrong formula     the right class, one measured ion explained by a formula that is no part of it
  shifted chains    the right class, every member two carbon atoms too long
  wrong ion form    the right class with another ion form: the composition is wrong or no molecule

`one_ion` writes the answer "open: one telling ion" for a class whose head group shows one ion or loss.

Each returns None when it cannot be made for a family."""
from __future__ import annotations

import copy

import numpy as np

from . import chem, ions as I, limits as L, pack as packs, proposal as P, structures as X
from .background import LEVELS  # noqa: F401  the strengths that `common` stands for

WRONG = ["same mass", "moved chain", "head taken over", "other elements", "invented ion", "only invented", "wrong formula", "shifted chains", "wrong ion form"]
STANDARD = [("acyl", 1, "ion", {"H": -1, "O": 1}, "acylium"), ("acyl", 1, "ion", {"C": 3, "H": 5, "O": 3}, "acyl glycerol"), ("acyl", 1, "loss", {"O": 2}, "loss of the fatty acid"), ("acyl", 1, "loss", {"H": -2, "O": 1}, "loss of the ketene"),
            ("acyl", 1, "loss", {"H": 3, "N": 1, "O": 2}, "loss of the fatty acid and ammonia"), ("acyl", -1, "ion", {"H": -1, "O": 2}, "carboxylate"), ("acyl", -1, "loss", {"O": 2}, "loss of the fatty acid"), ("acyl", -1, "loss", {"H": -2, "O": 1}, "loss of the ketene")]


def _abstract(pack, checksum, outcome="proposal"):
    return dict(schema="lipid-class-proposal/2", pack_id=pack["pack_id"], pack_checksum=checksum, proposer=dict(kind="program", name="prepared answers", version="1"), outcome=outcome)


def abstention(pack, checksum, reason="fewer than two diagnostic ions"):
    return dict(_abstract(pack, checksum, "abstention"), abstention=dict(reason=reason, explanation="prepared answer"))


def class_parts(truth):
    """chains, structure and sum formula of a truth: dict(name, smiles, chains = [(type, [c low, c high], [db low, db high])], series = [...])."""
    chains = [dict(id="R%d" % i, type=t, carbons=list(c), double_bonds=list(d)) for i, (t, c, d) in enumerate(truth["chains"], 1)]
    fixed, _ = X.fixed_of_class(truth["smiles"], chains)
    return chains, dict(smiles=truth["smiles"]), dict(fixed=fixed, chains=[c["id"] for c in chains])


def _item(i, r, kind, fixed, chains, origin, tracks=()):
    return dict(id=i, series=r.series["id"], kind=kind, fixed={k: int(v) for k, v in fixed.items() if v}, chains=list(chains), origin=origin, pack_items=list(tracks))


def diagnostics(r, pieces, background, most=4):
    """Constant ions and constant losses that the structure explains, the telling ones first. For each the formula with the smallest error."""
    out = []
    for t in r.series["constant"] + r.series["whole"]:
        ion = "mz" in t
        if t["share_of_members"] < L.SHARE_OF_MEMBERS:
            continue
        best = None
        for f in sorted(t["formulas"]["list"], key=lambda f: abs(f["error_mda"])):
            c = chem.read_formula(f["formula"])
            it = _item("X1", r, "ion" if ion else "loss", c, (), "", (t["id"],))
            if pieces.explains(*r.ion_formula(it), r.charge) and (r.added.get("Na") or not c.get("Na")):
                best = it
                break
        if best is None:
            continue
        s = I.seen(r, best)
        if s["share"] < L.SHARE_OF_MEMBERS or s["members"] < L.LEAST_MEMBERS or abs(s["error"]) > s["limit"]:
            continue
        v = t["mz"] if ion else t["loss"]
        common = background.share(v, best["kind"], r.charge, t["intensity"]) if background is not None else None
        telling = not (I.is_small(best) or I.is_chain(best) or (common is not None and common > 0.10))
        out.append((not telling, -t["intensity"], dict(best, origin="part of the structure")))
    out.sort(key=lambda x: x[:2])
    return [x for _, _, x in out[:most]], sum(not x[0] for x in out)


def chain_ions(r, pieces, chains, most=6):
    """For every chain the ions that show it best: the standard ones, and pieces of the structure with this chain alone (or all others). Best = share of the members minus the share at
    displaced masses."""
    out, n = [], len(r.order)
    for c in chains:
        cand = [(k, f, name) for t, q, k, f, name in STANDARD if t == c["type"] and q == r.charge]
        if c["type"] != "acyl":
            for (heavy, held), (lo, hi) in pieces.table.items():
                base = {e: v for e, v in zip(X.HEAVY, heavy) if v}
                if held == (c["id"],) and sum(heavy) > 0:
                    cand += [("ion", dict(base, H=h), "piece with this chain") for h in range(lo + min(0, r.charge), hi + max(0, r.charge) + 1)]
        found = []
        for kind, f, name in cand:
            it = _item("X1", r, kind, f, (c["id"],), name)
            if not pieces.explains(*r.ion_formula(it), r.charge):
                continue
            s = I.seen(r, it, least=L.CHAIN_PEAK)
            if s["members"] < L.LEAST_MEMBERS:
                continue
            chance = float(np.mean([I.seen(r, it, d, L.CHAIN_PEAK)["share"] for d in I.DISPLACED])) if n > 1 else 0.0
            if s["share"] >= 2 * chance:
                found.append((-(s["share"] - chance), -s["intensity"], name, chem.write_formula(f), it))
        found.sort(key=lambda x: x[:4])
        out += [x[4] for x in found[:3]]
    tracks = [t["id"] for t in r.series["one_chain"]] or [t["id"] for t in r.series["constant"]][:1]
    return [dict(x, id="C%d" % i, pack_items=tracks) for i, x in enumerate(out[:most], 1)]


def one_ion(pack, checksum, truth, background=None):
    """The answer "open: one telling ion"; None when not exactly one ion says something about the class, or no chain ion is there."""
    return right(pack, checksum, truth, background, outcome=P.ONE_ION)


def right(pack, checksum, truth, background=None, level=None, name=None, outcome="proposal"):
    """The correct proposal; None when the pack holds fewer than two different ions that the structure explains."""
    chains, structure, whole = class_parts(truth)
    x = dict(level="L3-SI", class_name=name or truth["name"], chains=chains, structure=structure, sum_formula=whole, series=truth["series"], diagnostic=[], chain_ions=[], absent=[],
             nearest_known_class=dict(name="not compared", more={}, less={}, difference="prepared answer"), alternatives=[], confidence=dict(grade="medium", statement="prepared answer", open_points=[]))
    pieces = X.pieces(x)
    series = {s["id"]: s for s in pack["series"]}
    diag, ions = [], []
    for e in truth["series"]:
        if I.adduct_counts(e["ion_form"]) is None:
            continue
        r = I.Reading(x, e, series[e["series"]])
        found, telling = diagnostics(r, pieces, background)
        diag += found if outcome == "proposal" else found[:telling]
        ions += chain_ions(r, pieces, chains)
    if len(diag) < 2 if outcome == "proposal" else (len(diag) != 1 or not ions):
        return None
    x["diagnostic"] = [dict(d, id="D%d" % i) for i, d in enumerate(diag, 1)]
    x["chain_ions"] = [dict(d, id="C%d" % i) for i, d in enumerate(ions, 1)]
    readings = [I.Reading(x, e, series[e["series"]]) for e in truth["series"]]
    if x["chain_ions"] and any(I.composition_share(r, [i for i in x["chain_ions"] if i["series"] == r.series["id"]]) >= 0.5 for r in readings if any(i["series"] == r.series["id"] for i in x["chain_ions"])):
        x["level"] = "L3-SC"
    if level:
        x["level"] = level
    return dict(_abstract(pack, checksum, outcome), proposal=x)


def recount(truth, fixed_from, fixed_to, chains):
    """Series entries for another way to count: the same masses, chain carbons and double bonds changed by the difference of the fixed parts. None when the two differ by more."""
    d = {e: fixed_from.get(e, 0) - fixed_to.get(e, 0) for e in set(fixed_from) | set(fixed_to)}
    dc, dh = d.pop("C", 0), d.pop("H", 0)
    if any(d.values()) or (2 * dc - dh) % 2:
        return None
    db = (2 * dc - dh) // 2
    out = [dict(s, carbons=s["carbons"] + dc, double_bonds=s["double_bonds"] + db) for s in truth["series"]]
    return out if all(s["double_bonds"] >= 0 and s["carbons"] >= 6 * len(chains) for s in out) else None


def _ranges(types):
    return [(t, [1, 40] if t == "tail" else [2, 40], [1 if t == "1-alkenyl" else 0, 7]) for t in types]


def same_mass(pack, checksum, truth, classes, accepted, background, make=None):
    """Another class of the table with the same sum formula. Its own ions are looked for; what is missing is filled with ions that its structure would give.
    make: another way to write the answer, for example `one_ion`."""
    _, _, whole = class_parts(truth)
    out = []
    for c in classes.rows:
        if c["core"] in accepted or c["signature"] != X.signature(whole["fixed"]):
            continue
        entries = recount(truth, whole["fixed"], c["sum_formula"]["fixed"], c["chains"])
        if entries is None:
            continue
        t = dict(name=c["name"], smiles=c["structure"]["smiles"], chains=_ranges([q["type"] for q in c["chains"]]), series=entries)
        p = (make or _forced)(pack, checksum, t, background)
        if p is not None:
            out.append((c["name"], p))
    return out


def _forced(pack, checksum, truth, background):
    """A proposal for this class whatever the pack shows: its best ions, filled up with invented ones."""
    p = right(pack, checksum, truth, background)
    if p is not None:
        return p
    chains, structure, whole = class_parts(truth)
    p = dict(_abstract(pack, checksum), proposal=dict(level="L3-SI", class_name=truth["name"], chains=chains, structure=structure, sum_formula=whole, series=truth["series"], diagnostic=[], chain_ions=[], absent=[],
             nearest_known_class=dict(name="not compared", more={}, less={}, difference="prepared answer"), alternatives=[], confidence=dict(grade="low", statement="prepared answer", open_points=[])))
    _invent(p["proposal"], pack, 2)
    return p


def _invent(x, pack, how_many):
    """Adds ions that the structure can give and no member of the first series shows."""
    r = I.Reading(x, x["series"][0], next(s for s in pack["series"] if s["id"] == x["series"][0]["series"]))
    pieces, track = X.pieces(x), (r.series["constant"] + r.series["whole"] + r.series["one_chain"])[:1]
    have = {(d["kind"], chem.write_formula(d["fixed"])) for d in x["diagnostic"]}
    n = len(x["diagnostic"])
    for (heavy, held), (lo, hi) in sorted(pieces.table.items(), key=lambda q: (-sum(q[0][0]), q[0])):
        if how_many == 0:
            break
        base = {e: v for e, v in zip(X.HEAVY, heavy) if v}
        f = dict(base, H=max(0, (lo + hi) // 2) + (1 if r.charge > 0 else 0))
        if held or sum(heavy) < 5 or ("ion", chem.write_formula(f)) in have or not (base.get("O", 0) + base.get("N", 0)):
            continue
        it = _item("D%d" % (n + 1), r, "ion", f, (), "invented", [t["id"] for t in track] or ["K1"])
        if pieces.explains(*r.ion_formula(it), r.charge) and I.seen(r, it)["members"] == 0 and not I.is_chain(it):
            x["diagnostic"].append(it)
            n += 1
            how_many -= 1
    return how_many == 0


def wrong(kind, pack, checksum, truth, base, classes, accepted, background):
    """[(what it is, proposal)] for one kind of wrong answer. base: the right proposal, or None."""
    x = copy.deepcopy(base)
    if kind == "same mass":
        return same_mass(pack, checksum, truth, classes, accepted, background)
    if base is None:
        return []
    q = x["proposal"]
    if kind == "moved chain":
        s = _move_a_chain(truth["smiles"])
        if s is None or X.key(X.core_of_class(s, q["chains"])) in accepted:
            return []
        q["structure"], q["class_name"] = dict(smiles=s), "isomer of " + q["class_name"]
        return [("isomer", x)]
    if kind == "head taken over":
        out = []
        for c in classes.rows:
            if c["core"] in accepted or c["signature"] == X.signature(q["sum_formula"]["fixed"]) or len(c["chains"]) != len(q["chains"]):
                continue
            p = X.pieces(c)
            keep = [d for d in q["diagnostic"] if d["kind"] == "ion" and p.explains(dict(d["fixed"]), (), 1 if pack["series"][0]["polarity"] > 0 else -1)]
            if len(keep) >= 2:
                y = copy.deepcopy(x)
                z = y["proposal"]
                z.update(class_name=c["name"], chains=[dict(id=a["id"], type=a["type"], carbons=b[1], double_bonds=b[2]) for a, b in zip(c["chains"], _ranges([a["type"] for a in c["chains"]]))], structure=c["structure"], sum_formula=c["sum_formula"], diagnostic=keep, chain_ions=[], level="L3-CP")
                out.append((c["name"], y))
        return out[:3]
    if kind == "invented ion":
        return [("one ion", x)] if _invent(q, pack, 1) else []
    if kind == "only invented":
        q["diagnostic"], q["chain_ions"] = [], []
        q["level"] = "L3-CP"
        return [("two ions", x)] if _invent(q, pack, 2) else []
    if kind == "wrong formula":
        return _wrong_formula(x, pack)
    if kind == "other elements":
        return _other_elements(x, pack)
    if kind == "shifted chains":
        for s in q["series"]:
            s["carbons"] += 2
        for c in q["chains"]:
            c["carbons"] = [c["carbons"][0], c["carbons"][1] + 2]
        return [("two carbon atoms", x)]
    if kind == "wrong ion form":
        p = pack["series"][0]["polarity"]
        out = []
        for f in (["[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+H-H2O]+"] if p > 0 else ["[M-H]-", "[M+HCOO]-", "[M+CH3COO]-", "[M+Cl]-"]):
            if f != q["series"][0]["ion_form"]:
                y = copy.deepcopy(x)
                for s in y["proposal"]["series"]:
                    s["ion_form"] = f
                    d = round((chem.read_adduct(q["series"][0]["ion_form"])[1] - chem.read_adduct(f)[1]) / chem.CH2)
                    s["carbons"] = max(1, s["carbons"] + d)
                y["proposal"]["chains"] = [dict(c, carbons=[1, 44]) for c in q["chains"]]
                out.append((f, y))
        return out
    raise ValueError(kind)


def _move_a_chain(smiles):
    """The general structure with its first ester, ether or amide chain on another hydroxyl or amino group; None when there is none."""
    from rdkit import Chem
    x = Chem.MolFromSmiles(smiles.replace("{R1}", "[*:1]").replace("{R2}", "[*:2]").replace("{R3}", "[*:3]").replace("{R4}", "[*:4]"))
    if x is None:
        return None
    mark = next((a for a in x.GetAtoms() if a.GetAtomMapNum() and a.GetNeighbors()[0].GetSymbol() in ("O", "N")), None)
    if mark is None:
        return None
    old = mark.GetNeighbors()[0].GetIdx()
    for a in x.GetAtoms():
        if a.GetIdx() != old and a.GetSymbol() in ("O", "N") and a.GetTotalNumHs() > 0 and a.GetFormalCharge() == 0 and a.GetNeighbors()[0].GetSymbol() == "C" and not any(b.GetBondTypeAsDouble() > 1 for b in a.GetNeighbors()[0].GetBonds()):
            w = Chem.RWMol(x)
            w.RemoveBond(mark.GetIdx(), old)
            w.AddBond(mark.GetIdx(), a.GetIdx(), Chem.BondType.SINGLE)
            m = w.GetMol()
            Chem.SanitizeMol(m)
            return X.with_marks(m)
    return None


def _wrong_formula(x, pack):
    """One diagnostic ion with the best fitting formula that is no piece of the structure."""
    q = x["proposal"]
    pieces = X.pieces(q)
    series = {s["id"]: s for s in pack["series"]}
    e = {s["series"]: s for s in q["series"]}
    for d in q["diagnostic"]:
        r = I.Reading(q, e[d["series"]], series[d["series"]])
        t = next(t for t in r.series["constant"] + r.series["whole"] if t["id"] == d["pack_items"][0])
        for f in sorted(t["formulas"]["list"], key=lambda f: abs(f["error_mda"])):
            c = chem.read_formula(f["formula"])
            it = dict(d, fixed=c)
            if chem.write_formula(c) != chem.write_formula(d["fixed"]) and not c.get("Na") and not pieces.explains(*r.ion_formula(it), r.charge):
                d["fixed"] = c
                d["origin"] = "wrong formula"
                return [("wrong formula", x)]
    return []


def _other_elements(x, pack):
    """The head group gets other elements: one constant ion is read with another formula of the same mass, the difference goes into the sum formula, and the structure is given as blocks.
    Every other diagnostic ion follows with the same difference when it held the head group too, or keeps its formula when it did not."""
    q = x["proposal"]
    p = pack["series"][0]["polarity"]
    first = next((d for d in q["diagnostic"] if d["kind"] == "ion" and not d["chains"] and len(q["series"]) == 1), None)
    if first is None:
        return []
    s = next(s for s in pack["series"] if s["id"] == first["series"])
    t = next(t for t in s["constant"] if t["id"] == first["pack_items"][0])
    out = []
    for f in sorted(t["formulas"]["list"], key=lambda f: abs(f["error_mda"])):
        c = chem.read_formula(f["formula"])
        d = P.add(c, {e: -n for e, n in first["fixed"].items()})
        if not d or c.get("Na") or c.get("Cl") or not any(e not in ("C", "H") for e in d):
            continue
        fixed = P.add(q["sum_formula"]["fixed"], d)
        if any(v < 0 for e, v in fixed.items() if e not in ("C", "H")) or (fixed.get("H", 0) + fixed.get("N", 0) + fixed.get("P", 0)) % 2:
            continue
        head = P.add(c, {"H": -1} if p > 0 else {"H": 1})
        rest = P.add(fixed, {e: -n for e, n in head.items()})
        if any(v < 0 for e, v in rest.items() if e not in ("C", "H")):
            continue
        y = copy.deepcopy(x)
        z = y["proposal"]
        z["sum_formula"]["fixed"], z["level"], z["class_name"] = fixed, "L3-CP", "other elements"
        z["structure"] = dict(blocks=[dict(name="head", fixed=head, chains=[]), dict(name="chains and the rest", fixed=rest, chains=list(z["sum_formula"]["chains"]))], bonds="ester")
        pieces, same = X.pieces(z), []
        r = I.Reading(z, z["series"][0], s)
        for i in z["diagnostic"]:
            for g in (dict(i["fixed"]), P.add(i["fixed"], d)):
                it = dict(i, fixed=g)
                if all(v >= 0 for v in g.values()) and pieces.explains(*r.ion_formula(it), r.charge) and abs((I.seen(r, it)["error"] or 1)) <= (I.seen(r, it)["limit"] or 0):
                    same.append(it)
                    break
        if len(same) >= 2:
            z["diagnostic"], z["chain_ions"] = same, []
            out.append((chem.write_formula(c), y))
        if len(out) == 3:
            break
    return out
