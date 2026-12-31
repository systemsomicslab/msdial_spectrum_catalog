"""Tests a class proposal against its evidence pack, by arithmetic only.

  python tools/lipid_proposal/verify.py --pack PACK.json --background background.parquet [--classes classes.tsv] [--hidden CLASS|CLASS] [--out FOLDER] [--short] PROPOSAL.json ...

Every test answers "pass", "fail" or "not testable" (the diagnostic ions also "one ion"), with numbers and a reason. A proposal passes when no test fails and every test in NEEDED passes.
"open: one telling ion" is a verdict of its own: nothing speaks against the class, its chain ions fit, but only one ion or loss says something about its head group. It is not a pass.
What a pass does not prove stands in the answer (`does_not_prove`), and with every pass the text `a_person_must_read`. Whether MS-DIAL knows the class already is said apart from the
evidence (`novelty`). Nothing that this program says means that a class is new.

--background  table of background.py; without it nobody can say which ions are common, and no proposal passes
--hidden      classes that are treated as unknown (blind test): left out of the background and of the comparison with known classes
--short       only the names of the tests and their results. The long answer can hold names of known classes that rest on private data: do not give it to a model
--out         also writes reading_list.tsv: the answers that a person must read
Exit code 0: every proposal passes; 2: at least one does not."""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import background as B, files, ions as I, limits as L, pack as packs, proposal as P, structures as X  # noqa: E402

NAME = "lipid-verification/2"
NEEDED = ("form", "structure", "precursor", "diagnostic ions", "decoy")
ISOTOPE = "13C2 for H2"                # needed as well in a time of flight series whose masses nobody measured
ONE_ION = P.ONE_ION
READ = {"pass": "Other classes whose head group has the same formula fit these ions equally well. This is no identification, and it does not say that the class is new. A person must read it before the class is named.",
        ONE_ION: "Only one ion or loss says something about the head group, and other classes can share it. This is not accepted. A person must read it.",
        "shifted": "The MS/MS masses of these runs are off by more than the limit of a formula, so no test of the fragments could be made. This is not accepted. A person must read it."}
NO_MATCH = "no match in the small table (says nothing about new)"
PPM = {True: {"Orbitrap": 5.0, "TOF": 10.0}, False: {"Orbitrap": 8.5, "TOF": 17.0}}          # with and without the mass shift of the run
PRECURSOR_SHARE = 0.8
COMMON = 0.10                          # mean share over the known classes, at the strength that the ion has here
COUNTING = 2                           # diagnostic ions that count
CHAIN_SHARE, CHANCE = 0.5, 0.5         # members whose chains are explained; share at displaced masses against it
ABSENT = 0.10                          # members with an ion that must be absent, and members that may look like an M+2 peak: one of ten may be mixed
M1 = (0.8, 1.2)                        # median of measured / calculated M+1 over the members
MAIN, UNEXPLAINED = 0.1, 0.4           # main tracks; share of their intensity that the structure may leave open
FOREIGN = 0.5                          # a main ion that so many spectra of a known class show, and that the structure does not explain
ORDER, LEAST_RUNS = 0.8, 3
CHAIN_CARBONS = (11, 27)              # mean carbon atoms per chain at which another class with the same formula is worth a thought
HEAVY_ISOTOPES = {"C": 0.0107 / 0.9893, "H": 0.000115, "N": 0.00364 / 0.99636, "O": 0.00038 / 0.99757, "S": 0.0075 / 0.9499, "Si": 0.04685 / 0.92223}
DOES_NOT_PROVE = ["which isomer it is: positions of the chains, of double bonds, hydroxyl groups and branches, the kind of a sugar, stereo",
                  "that the formula of an ion is the only one that fits its mass: see `other_formulas`",
                  "that the members are one compound class in every study: the pack is a consensus",
                  "that the compound is made by the organism, or that it is no fragment made in the source",
                  "the structure itself: that needs a standard with retention time and MS/MS"]


def _t(result, reason, **numbers):
    return dict(result=result, reason=reason, **packs.rounded(numbers))


def shifted(r):
    """Are the MS/MS masses of this series known to be off? Then no fragment speaks for or against a formula."""
    return (r.series.get("ms2_masses") or {}).get("status") == "shifted"


def _off(readings):
    return "the MS/MS masses of %s are off (median %s ppm), so fragments say nothing here" % (", ".join(r.series["id"] for r in readings if shifted(r)), "/".join(str(r.series["ms2_masses"]["median_ppm"]) for r in readings if shifted(r)))


def _members_of(x):
    """Compositions of the chains, by their declared ranges, for one sum: the first one that fits; None when none does."""
    chains = x["chains"]

    def walk(k, n, m):
        if k == len(chains):
            return [] if (n, m) == (0, 0) else None
        c = chains[k]
        rest = chains[k + 1:]
        a, b = sum(y["carbons"][0] for y in rest), sum(y["carbons"][1] for y in rest)
        lo, hi = sum(y["double_bonds"][0] for y in rest), sum(y["double_bonds"][1] for y in rest)
        for i in range(max(c["carbons"][0], n - b), min(c["carbons"][1], n - a) + 1):
            for j in range(max(c["double_bonds"][0], m - hi), min(c["double_bonds"][1], m - lo) + 1):
                if c["type"] == "1-alkenyl" and j < 1:
                    continue
                if P.smiles_of_chain(c["type"], i, j) is None:
                    continue
                q = walk(k + 1, n - i, m - j)
                if q is not None:
                    return [(c["id"], (c["type"], i, j)), *q]
        return None
    return lambda n, m: walk(0, n, m)


def structure_test(x, readings):
    """Is there a valid molecule for every member?"""
    if not x["structure"].get("smiles"):
        return _t("not testable", "only building blocks are given: nothing shows that they make a molecule", molecules=0)
    find, bad, n = _members_of(x), [], 0
    for r in readings:
        for m in r.members:
            q = find(m["carbons"], m["bonds"])
            if q is None:
                bad.append(f"{m['id']}: no chains within the stated ranges give {m['carbons']}:{m['bonds']}")
                continue
            text = X.fill(x["structure"]["smiles"], dict(q))
            f = P.formula_of_smiles(text)
            if f is None:
                return _t("not testable", "RDKit is not here")
            want = P.add(x["sum_formula"]["fixed"], P.chain_unit(m["carbons"], m["bonds"]))
            if f == "unreadable" or "." in text or f != want:
                bad.append(f"{m['id']}: the molecule is not valid or has another formula")
            n += 1
    return _t("fail", "; ".join(bad[:3]), molecules=n, wrong=len(bad)) if bad else _t("pass", "a valid molecule for every member", molecules=n)


def precursor_test(readings, run_shift):
    bad, unsure, numbers = [], [], []
    for r in readings:
        if r.added is None:
            bad.append(f"{r.series['id']}: {r.form} is no ion of one molecule with one charge")
            continue
        ppm = np.array([(m["precursor"] - m["calculated"]) / m["calculated"] * 1e6 for m in r.members])
        lim = np.array([PPM[run_shift][L.accuracy(m["accuracy"])] for m in r.members])
        ok = float((np.abs(ppm) <= lim).mean())
        numbers.append(dict(series=r.series["id"], median_ppm=float(np.median(ppm)), worst_ppm=float(ppm[np.abs(ppm).argmax()]), members_within=ok, limit_ppm=float(np.median(lim))))
        if ok < PRECURSOR_SHARE or abs(np.median(ppm)) > np.median(lim):
            more = abs(r.series["ms2_masses"]["median_ppm"]) if shifted(r) else 0.0          # a run whose fragments are off can have a precursor that is off as much
            (unsure if more and (np.abs(ppm) <= lim + more).mean() >= PRECURSOR_SHARE else bad).append(f"{r.series['id']}: {ok:.0%} of the members agree, median error {np.median(ppm):.1f} ppm")
    if not bad and unsure:
        return _t("not testable", "; ".join(unsure) + ", within the measured error of these runs", series=numbers)
    return _t("fail", "; ".join(bad), series=numbers) if bad else _t("pass", "the members have the calculated m/z", series=numbers)


def ion_form_test(readings, relations):
    """Partner ions inside a series, and the difference between two series, must fit the stated ion forms."""
    bad, good = [], 0
    for r in readings:
        for q in r.series["ion_form"]["partners"]:
            if q["members"] >= max(L.LEAST_MEMBERS, L.SHARE_OF_A_TYPE * len(r.members)) and q["members"] >= 2 * q["members_by_chance"]:
                if any(I.adduct_counts(a) == r.added for a, _ in q["this_and_partner"]):
                    good += 1
                else:
                    bad.append(f"{r.series['id']}: {q['members']} members have a partner ion {q['difference']:+.4f} away, which {r.form} does not explain")
    by = {r.series["id"]: r for r in readings}
    for q in relations:
        a, b = by.get(q["a"]), by.get(q["b"])
        if a and b and q["forms"]:
            if any([I.adduct_counts(v) for v in f] == [a.added, b.added] for f in q["forms"]) and _same_molecules(a, b, q["difference"]):
                good += 1
            else:
                bad.append(f"{q['a']} and {q['b']} elute together {q['difference']:+.4f} apart, but the stated forms or compositions do not give this")
    if bad:
        return _t("fail", "; ".join(bad), agree=good)
    return _t("pass", "partner ions agree with the stated forms", agree=good) if good else _t("not testable", "no partner ion tells the forms apart")


def _same_molecules(a, b, d):
    """Do members of two series with the stated difference have one neutral formula?"""
    n = 0
    for m in a.members:
        for q in b.members:
            if abs(m["precursor"] - q["precursor"] - d) <= 2 * L.ONE_DIFFERENCE:
                n += (m["carbons"], m["bonds"]) == (q["carbons"], q["bonds"])
    return n > 0


def isotope_test(x, readings):
    ratio = []
    for r in readings:
        if r.added is None:
            continue
        for m, q in zip(r.members, r.series["members"]):
            i = q.get("isotopes")
            if i and i["m1"]:
                f = P.add(x["sum_formula"]["fixed"], r.added, P.chain_unit(m["carbons"], m["bonds"]))
                ratio.append(i["m1"] / sum(HEAVY_ISOTOPES.get(e, 0) * n for e, n in f.items()))
    if len(ratio) < L.LEAST_MEMBERS:
        return _t("not testable", "fewer than 3 members have a measured M+1")
    v = float(np.median(ratio))
    ok = M1[0] <= v <= M1[1]
    return _t("pass" if ok else "fail", "M+1 %s the formula (M+2 is not tested: the stored value can miss 34S and 37Cl)" % ("agrees with" if ok else "contradicts"), measured_over_calculated=v, members=len(ratio), limits=list(M1))


def diagnostic_test(x, by, pieces, background):
    """Every diagnostic ion must come from the structure and be seen; at least two of them must say something. In a series whose masses are off only the first can be asked."""
    rows, bad, unsure = [], [], False
    for i in x["diagnostic"]:
        r = by[i["series"]]
        s = I.seen(r, i)
        fixed, chains = r.ion_formula(i)
        why = [] if pieces.explains(fixed, chains, r.charge) else ["is no piece of the structure"]
        if shifted(r):
            rows.append(dict(id=i["id"], passes=not why, counts=False, why="; ".join(why) or "the masses of this series are off", seen_in=s["share"], error_mda=None if s["error"] is None else s["error"] * 1000,
                             error_low_mda=None, error_high_mda=None, intensity=s["intensity"], share_over_classes=None))
            unsure = True
            if why:
                bad.append(f"{i['id']} " + ", ".join(why))
            continue
        if s["share"] < L.SHARE_OF_MEMBERS or s["members"] < L.LEAST_MEMBERS:
            why.append(f"is seen in {s['members']} of {s['of']} members only")
        elif abs(s["error"]) > s["limit"]:
            why.append(f"misses the measured mass by {s['error'] * 1000:.1f} mDa")
        open_chain = 0 < len(i["chains"]) < len(r.order)
        if open_chain and not why:
            chance = float(np.mean([I.seen(r, i, d)["share"] for d in I.DISPLACED]))
            if chance > CHANCE * s["share"]:
                why.append(f"is seen as often at displaced masses ({chance:.0%})")
        common = None
        if background is not None and not i["chains"]:
            v = I.chem.mass_of(i["fixed"]) - (r.charge * I.chem.ELECTRON if i["kind"] == "ion" else 0)
            common = background.share(v, i["kind"], r.charge, s["intensity"])
        no_sign = "a small loss that most compounds show" if I.is_small(i) else "a plain fatty chain" if I.is_chain(i) else "common to many classes" if common is not None and common > COMMON else "an ion of an open chain" if open_chain else None
        rows.append(dict(id=i["id"], passes=not why, counts=not why and no_sign is None, why="; ".join(why) or no_sign or "", seen_in=s["share"], error_mda=None if s["error"] is None else s["error"] * 1000,
                         error_low_mda=None if s["low"] is None else s["low"] * 1000, error_high_mda=None if s["high"] is None else s["high"] * 1000, intensity=s["intensity"], share_over_classes=common))
        if why:
            bad.append(f"{i['id']} " + ", ".join(why))
    n = sum(q["counts"] for q in rows)
    if bad:
        return _t("fail", "; ".join(bad), counting=n, ions=rows)
    if background is None:
        return _t("not testable", "without the background nobody knows whether these ions are common", counting=n, ions=rows)
    if n < COUNTING and unsure:
        return _t("not testable", _off(by.values()), counting=n, ions=rows)
    if n < COUNTING:
        return _t("fail", f"{n} of them say something about the class, {COUNTING} are needed", counting=n, ions=rows)
    return _t("pass", f"{n} diagnostic ions count", counting=n, ions=rows)


def chain_share(r, own):
    """How many members do these chain ions explain, and how many at displaced masses? Asked of all of them together, and of each kind (one formula, for all chains) alone: the more kinds are
    taken together, the more often chance fits as well, and a right answer must not fail because it names more of them. (fits, numbers) of all together when they fit, else of the best kind that does."""
    kinds = {}
    for i in own:
        kinds.setdefault((i["kind"], tuple(sorted(i["fixed"].items())), len(i["chains"])), []).append(i)
    rows = []
    for q in [own, *(kinds.values() if len(kinds) > 1 else ())]:
        true, chance = I.composition_share(r, q), [I.composition_share(r, q, d) for d in I.DISPLACED]
        mean = float(np.mean(chance))
        rows.append((true >= CHAIN_SHARE and mean <= CHANCE * true, dict(series=r.series["id"], explained=true, by_chance=mean, by_chance_highest=max(chance), ions=[i["id"] for i in q])))
        if rows[0][0]:
            break
    return max(rows[1:], key=lambda q: q[1]["explained"] - q[1]["by_chance"] if q[0] else -1.0) if any(q[0] for q in rows[1:]) else rows[0]


def chain_test(x, readings, pieces):
    """Do the chain ions explain the composition, and do they come from the structure? Asked of the series that has chain ions; needed for a molecular species and for ethers."""
    if not x["chain_ions"]:
        need = x["level"] in ("L3-SC", "L3-SP") and len(x["chains"]) > 1
        return _t("fail" if need else "not testable", "no chain ion is given" + (", but the level claims the chains" if need else ""))
    bad, numbers, unsure = [], [], False
    for i in x["chain_ions"]:
        r = next(q for q in readings if q.series["id"] == i["series"])
        if not pieces.explains(*r.ion_formula(i), r.charge):
            bad.append(f"{i['id']} is no piece of the structure")
    best = None
    for r in readings:
        own = [i for i in x["chain_ions"] if i["series"] == r.series["id"]]
        if own and shifted(r):
            unsure = True
        elif own:
            ok, row = chain_share(r, own)
            numbers.append(row)
            best = bool(best) or ok
    ethers = P.ether_chains(x)
    for c in ethers:
        q = [(r, i) for r in readings for i in x["chain_ions"] if i["series"] == r.series["id"] and i["chains"] == [c]]
        s = [I.seen(r, i, least=L.CHAIN_PEAK)["share"] for r, i in q if not shifted(r)]
        if not q or (s and max(s) < CHAIN_SHARE):
            bad.append(f"the ether chain {c} has no ion of its own in half of the members")
    if bad:
        return _t("fail", "; ".join(bad), series=numbers)
    if not best and unsure:
        return _t("not testable", _off(readings), series=numbers)
    if not best:
        need = x["level"] in ("L3-SC", "L3-SP") or bool(ethers)
        return _t("fail" if need else "not testable", "the chain ions do not explain the composition of half of the members, or do so at displaced masses too" + ("" if need else "; the level claims no chains"), series=numbers)
    return _t("pass", "the chain ions explain the composition", series=numbers)


def absent_test(x, by):
    if not x["absent"]:
        return _t("not testable", "no ion is said to be absent")
    rows, bad, tested = [], [], 0
    for i in x["absent"]:
        r = by[i["series"]]
        s, inside = I.seen(r, i), 0
        for m in r.members:
            v = r.values(i, m)[0]
            if len(v) and len(m["mz"]):
                v = m["precursor"] - v if i["kind"] == "loss" else v
                inside += bool(((v >= m["mz"].min()) & (v <= m["precursor"] - L.BELOW_PRECURSOR)).any())
        can = inside >= L.LEAST_MEMBERS
        tested += can
        rows.append(dict(id=i["id"], seen_in=s["share"], members_that_could_show_it=inside))
        if shifted(r):
            tested -= can
        elif s["share"] > ABSENT:
            bad.append(f"{i['id']} is seen in {s['members']} of {s['of']} members")
    if bad:
        return _t("fail", "; ".join(bad), ions=rows)
    return _t("pass", "the ions are absent", ions=rows) if tested else _t("not testable", "the spectra do not reach these masses, or their masses are off", ions=rows)


def contradiction_test(readings, pieces, background, easy=None):
    """Main ions that the structure does not explain, and ions that a known class shows instead. easy: pieces after breaks of bonds that break easily; the strongest ion or loss that the
    members share must be one of them. That a structure can give an ion by opening an aromatic ring or breaking a plain carbon chain is no reason for the strongest one."""
    bad, numbers = [], []
    if all(shifted(r) for r in readings):
        return _t("not testable", _off(readings), series=numbers)
    for r in readings:
        if shifted(r):
            continue
        t = I.explain_tracks(r, pieces, MAIN)
        total, left = sum(q[3] for q in t), [q for q in t if not q[4]]
        share = sum(q[3] for q in left) / total if total else 0.0
        shared = [q for q in I.explain_tracks(r, easy or pieces, MAIN) if q[0][0] in "KW"]
        top = max(shared, key=lambda q: q[3]) if shared else None
        numbers.append(dict(series=r.series["id"], main_tracks=len(t), unexplained=[q[0] for q in left], share=share, strongest=top[0] if top else None, strongest_explained=top[4] if top else None))
        if top and not top[4]:
            bad.append(f"{r.series['id']}: {top[0]}, the strongest ion or loss that the members share, is not explained by breaks of bonds that break easily")
        if share > UNEXPLAINED:
            bad.append(f"{r.series['id']}: {share:.0%} of the main ions stay unexplained ({', '.join(q[0] for q in left[:5])})")
        for q in left if background is not None else ():
            c = {k: v for k, v in background.classes(q[2], q[1], r.charge, min(q[3], B.LEVELS[1])).items() if v >= FOREIGN}
            common = background.share(q[2], q[1], r.charge, q[3])
            if c and common <= COMMON:
                bad.append(f"{r.series['id']}: {q[0]} is not explained, and is an ion of {', '.join(sorted(c)[:3])}")
    if not sum(q["main_tracks"] for q in numbers):
        return _t("not testable", "no main ion that most members share", series=numbers)
    return _t("fail", "; ".join(bad), series=numbers) if bad else _t("pass", "the structure explains the main ions", series=numbers)


def decoy_test(x, by, counting=()):
    """The same proposal with every fragment mass displaced must fail. counting: the one ion of a proposal that rests on one; it must not be found at any displaced mass."""
    n, least = [], 1 if counting else COUNTING
    asked = [i for i in x["diagnostic"] if not shifted(by[i["series"]]) and (not counting or i["id"] in counting)]
    if not asked:
        return _t("not testable", _off(by.values()))
    for d in I.DISPLACED:
        k = 0
        for i in asked:
            s = I.seen(by[i["series"]], i, d)
            k += s["share"] >= L.SHARE_OF_MEMBERS and s["members"] >= L.LEAST_MEMBERS and abs(s["error"]) <= s["limit"] and not I.is_small(i)
        n.append(k)
    worst = max(n)
    return _t("fail" if worst >= least else "pass", "at displaced masses %d diagnostic ions are found at most" % worst, found_at_displaced_masses=n)


def retention_test(readings):
    rows = [r.series["retention"] for r in readings if r.series["retention"]["runs"]]
    n = sum(q["runs"] for q in rows)
    if not n:
        return _t("not testable", "no run holds enough members")
    longer = sum(q["runs_where_longer_is_later"] for q in rows) / n
    with_db = sum((q["minutes_per_double_bond"] or {}).get("runs", 0) for q in rows)
    earlier = sum(q["runs_where_unsaturated_is_earlier"] for q in rows) / with_db if with_db else None
    wrong = [w for w, v, k in (("chain length", longer, n), ("double bonds", earlier, with_db)) if v is not None and v < ORDER]
    sure = [w for w, k in (("chain length", n), ("double bonds", with_db)) if w in wrong and k >= LEAST_RUNS]
    return _t("fail" if sure else "not testable" if wrong else "pass", "order of chain length and double bonds is right" if not wrong else "order of %s is wrong%s" % (" and ".join(sure or wrong), "" if sure else f", but in fewer than {LEAST_RUNS} runs"),
              runs=n, runs_with_double_bonds=with_db, longer_is_later=longer, unsaturated_is_earlier=earlier)


def isotope_partner_test(readings):
    """Are members M+2 peaks of other compounds? Two 13C (2.0067) then look like one H2 (2.0157), 9 mDa apart: within the limits of a time of flight instrument at m/z 600 and more."""
    q = [m.get("two_below") for r in readings for m in r.series["members"]]
    if not q or any(m is None for m in q):
        return _t("not testable", "the pack does not say whether an ion lies two mass units below")
    s = float(np.mean([m["looks_like_m2"] >= L.TWO_BELOW * m["spectra"] for m in q]))
    text = f"{s:.0%} of the members have, at the same time, an ion two 13C below that is at least twice as tall"
    return _t("fail" if s >= L.OFF - 1e-9 else "pass" if s <= ABSENT else "not testable", text, share=s, members=len(q))


def level_test(x, tests):
    if x["level"] in ("L4", "L5"):
        return _t("pass", "the level claims no structure")
    if x["level"] in ("L3-SP", "L3-SC") and len(x["chains"]) > 1 and tests["chain ions"]["result"] == "not testable":
        return _t("not testable", "the chain ions could not be tested")
    if x["level"] in ("L3-SP", "L3-SC") and len(x["chains"]) > 1 and tests["chain ions"]["result"] != "pass":
        return _t("fail", x["level"] + " claims the chains; the evidence allows L3-SI or L3-CP")
    if x["level"] == "L3-SP" or (not x["structure"].get("smiles") and x["level"] != "L3-CP"):
        return _t("fail", x["level"] + " needs a closed list of structures" if x["level"] == "L3-SP" else "building blocks without a structure allow L3-CP")
    return _t("pass", "the evidence allows " + x["level"])


# ------------------------------------------------------------------ does a table know it? (Whatever it says, it does not say that a class is new.)
class Classes:
    """The table of known classes with their cores and signatures."""

    def __init__(self, path=None):
        self.rows = []
        for r in files.read_tsv(path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "classes.tsv")):
            chains = [dict(id="R%d" % (i + 1), type=t, carbons=[12, 24], double_bonds=[1 if t == "1-alkenyl" else 0, 6]) for i, t in enumerate(r["chains"].split(","))]
            fixed, _ = X.fixed_of_class(r["smiles"], chains)
            self.rows.append(dict(name=r["name"], group=r["group"], known=r["in_msdial"] == "yes", chains=chains, structure=dict(smiles=r["smiles"]), core=X.key(X.core_of_class(r["smiles"], chains)),
                                  sum_formula=dict(fixed=fixed, chains=[c["id"] for c in chains]), signature=X.signature(fixed)))
        self.by_name = {r["name"]: r for r in self.rows}


def core_of(x):
    s = x["structure"].get("smiles")
    return X.key(X.core_of_class(s, x["chains"])) if s else None


def novelty(x, by, classes, hidden=()):
    """Is the proposed class one of MS-DIAL, perhaps under another name, and if only the formula is the same, does an ion tell the two apart?"""
    core, sign = core_of(x), X.signature(x["sum_formula"]["fixed"])
    same = [c["name"] for c in classes.rows if c["known"] and core is not None and c["core"] == core]
    rivals, blind = [], [n for n in same if n in hidden]
    counting = [i for i in x["diagnostic"] if not I.is_small(i) and not I.is_chain(i) and not i["chains"]]
    for c in classes.rows:
        if not c["known"] or c["name"] in same or c["signature"] != sign or c["name"] in hidden:
            continue
        p = X.pieces(c)
        told = [i["id"] for i in counting if not p.explains(*_ion_without_chains(by[i["series"]], i, c), by[i["series"]].charge)]
        carbons = np.median([m["carbons"] for r in by.values() for m in r.members]) + x["sum_formula"]["fixed"].get("C", 0) - c["sum_formula"]["fixed"].get("C", 0)
        if not CHAIN_CARBONS[0] <= carbons / len(c["chains"]) <= CHAIN_CARBONS[1]:
            told.append("chain length")
        rivals.append(dict(name=c["name"], told_apart_by=told))
    known = [n for n in same if n not in hidden]
    open_ = [r["name"] for r in rivals if not r["told_apart_by"]]
    status = "known" if known else "not told apart from a known class" if open_ else "hidden class" if blind else NO_MATCH
    return dict(status=status, same_structure=known + blind, same_formula=rivals)


def _ion_without_chains(r, item, c):
    """Formula of the ion of a diagnostic item, if the molecule were of class c (same sum formula, chains counted the way of c)."""
    fixed, chains = r.ion_formula(item)
    if item["kind"] == "ion":
        return fixed, ()
    # a loss without a chain leaves everything: the ion is the molecule of c, with its ion form, without the loss
    return P.add(c["sum_formula"]["fixed"], r.added, {e: -n for e, n in item["fixed"].items()}), tuple(sorted(c["sum_formula"]["chains"]))


# ------------------------------------------------------------------ all together
def verify(p, pack, checksum, classes, background=None, hidden=()):
    out = dict(schema=NAME, pack_id=pack["pack_id"], outcome=p.get("outcome") if isinstance(p, dict) else None)
    bad = P.check(p, pack, checksum)
    if not bad and p["outcome"] == "abstention":
        return dict(out, verdict="abstention", reason=p["abstention"]["reason"])
    tests = {"form": _t("fail", "; ".join(bad[:5])) if bad else _t("pass", "the proposal has the right form")}
    if bad:
        return dict(out, verdict="fail", failed=["form"], tests=tests)
    x = p["proposal"]
    series = {s["id"]: s for s in pack["series"]}
    entries = {e["series"]: e for e in x["series"]}
    lost = sorted({i["series"] for k in ("diagnostic", "chain_ions", "absent") for i in x[k]} - set(entries))
    pieces = X.pieces(x)
    if lost or pieces is None or any(I.adduct_counts(e["ion_form"]) is None for e in x["series"]):
        tests["form"] = _t("fail", f"ions of series without an ion form: {lost}" if lost else "the structure cannot be read" if pieces is None else "an ion form is not one molecule with one charge")
        return dict(out, verdict="fail", failed=["form"], tests=tests)
    readings = [I.Reading(x, entries[s], series[s]) for s in sorted(entries)]
    by = {r.series["id"]: r for r in readings}
    tests["structure"] = structure_test(x, readings)
    tests["precursor"] = precursor_test(readings, pack["policy"]["run_shift"])
    tests["ion form"] = ion_form_test(readings, pack["relations"])
    tests["isotopes"] = isotope_test(x, readings)
    tests["diagnostic ions"] = diagnostic_test(x, by, pieces, background)
    tests["chain ions"] = chain_test(x, readings, pieces)
    tests["absent ions"] = absent_test(x, by)
    tests[ISOTOPE] = isotope_partner_test(readings)
    tests["contradictions"] = contradiction_test(readings, pieces, background, X.pieces(x, easy=True))
    counting = [i["id"] for i in tests["diagnostic ions"]["ions"] if i["counts"]]
    one = len(counting) == 1 and tests["diagnostic ions"]["result"] == "fail" and all(i["passes"] for i in tests["diagnostic ions"]["ions"])
    tests["decoy"] = decoy_test(x, by, counting if one else ())
    tests["retention"] = retention_test(readings)
    tests["level"] = level_test(x, tests)
    if x["level"] in ("L4", "L5"):
        for k in ("diagnostic ions", "chain ions", "contradictions", "decoy"):          # a formula alone claims no fragment
            tests[k]["result"] = "not testable"
    if x["level"] in ("L4", "L5") and tests["structure"]["result"] == "not testable":
        tests["structure"]["reason"] = "the level claims no structure"
    failed = [k for k, t in tests.items() if t["result"] == "fail"]
    unmeasured = any(np.mean([m["accuracy"] == "Orbitrap" for m in r.members]) < 0.5 and (r.series.get("ms2_masses") or {}).get("status", "not measured") == "not measured" for r in readings)
    missing = [k for k in NEEDED + ((ISOTOPE,) if unmeasured else ()) if tests[k]["result"] == "not testable"]          # so L4 and L5 end as "open" at best: they claim no class, and a wrong class must not pass by claiming less
    if failed == ["diagnostic ions"] and one and tests["chain ions"]["result"] == "pass":
        failed, verdict = [], "open" if missing else ONE_ION
        tests["diagnostic ions"]["result"] = "one ion"
    else:
        verdict = "fail" if failed else "open" if missing else "pass" if p["outcome"] == "proposal" else ONE_ION
    read = READ.get("shifted" if verdict == "open" and any(map(shifted, readings)) else verdict)
    if read:
        out["a_person_must_read"] = read
    out.update(verdict=verdict, failed=failed, missing=missing, level=x["level"], tests=tests, novelty=novelty(x, by, classes, hidden),
               other_formulas=other_formulas(x, by), series_not_covered=sorted(set(series) - set(entries)), does_not_prove=DOES_NOT_PROVE)
    return out


def other_formulas(x, by):
    """How many other formulas fit the mass of each diagnostic ion as well, by the elements of the pack."""
    out = {}
    for i in x["diagnostic"]:
        for t in by[i["series"]].series["constant"] + by[i["series"]].series["whole"]:
            if t["id"] in i["pack_items"] and not i["chains"]:
                out[i["id"]] = max(0, t["formulas"]["count"] - 1)
    return out


def short(v):
    """The answer without reasons, numbers and names."""
    out = {k: v[k] for k in ("schema", "pack_id", "outcome", "verdict", "a_person_must_read") if k in v}
    if "tests" in v:
        out["tests"] = {k: t["result"] for k, t in v["tests"].items()}
    return out


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("proposals", nargs="+")
    q.add_argument("--pack", required=True)
    q.add_argument("--background")
    q.add_argument("--classes")
    q.add_argument("--hidden", default="")
    q.add_argument("--out")
    q.add_argument("--short", action="store_true")
    a = q.parse_args(argv)
    hidden = tuple(x for x in a.hidden.split("|") if x)
    text = files.read_text(a.pack)
    pack, classes = files.read_json(a.pack), Classes(a.classes)
    background = B.read(a.background, {B.relatives(h) for h in hidden}) if a.background else None
    wrong, reading = 0, []
    for f in a.proposals:
        p = files.read_json(f)
        v = verify(p, pack, packs.checksum(text), classes, background, hidden)
        wrong += v["verdict"] not in ("pass", "abstention")
        print(os.path.basename(f), v["verdict"], "" if a.short else "| " + v.get("novelty", {}).get("status", ""))
        for k, t in v.get("tests", {}).items():
            print("   %-16s %-12s %s" % (k, t["result"], "" if a.short else t["reason"]))
        if "a_person_must_read" in v:
            print("   READ:", v["a_person_must_read"])
            reading.append(dict(file=os.path.basename(f), verdict=v["verdict"], class_name=p["proposal"]["class_name"], why=v["a_person_must_read"]))
        if a.out:
            os.makedirs(a.out, exist_ok=True)
            files.write_text(packs.json.dumps(short(v) if a.short else v, ensure_ascii=False, indent=1) + "\n", os.path.join(a.out, os.path.splitext(os.path.basename(f))[0] + ".verified.json"))
    if a.out:
        files.write_tsv(reading, ["file", "verdict", "class_name", "why"], os.path.join(a.out, "reading_list.tsv"))
    return 2 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
