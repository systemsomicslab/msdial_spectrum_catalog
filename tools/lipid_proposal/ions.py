"""The ions of a pack against the ions of a proposal: plain arithmetic, used by the verifier, the scorer and the prepared answers."""
from __future__ import annotations

import functools
import itertools
import re

import numpy as np

from . import chem, limits as L, structures as X
from .proposal import SMALL, add

DISPLACED = chem.DISPLACED


def adduct_counts(text):
    """Element counts that an ion form adds to one molecule: '[M+NH4]+' -> {'N': 1, 'H': 4}; None when it is no form of one molecule with one charge."""
    a = chem.read_adduct(text)
    if not a or a[0] != 1 or abs(a[2]) != 1:
        return None
    parts = [(1 if s == "+" else -1, int(n or 1), chem.read_formula(chem._SPECIAL.get(g, g))) for s, n, g in re.findall(r"([+-])(\d*)([A-Za-z][A-Za-z0-9]*)", text[1:text.index("]")])]
    return add(*[{e: s * n * v for e, v in f.items()} for s, n, f in parts])


def member_views(series):
    """The members of a series of a pack as arrays."""
    out = []
    for m in series["members"]:
        q = (m.get("ms2") or {}).get("ions", [])
        out.append(dict(id=m["id"], c=m["c"], db=m["db"], precursor=m["precursor_mz"], accuracy=m["accuracy"], mz=np.array([i["mz"] for i in q]), loss=np.array([i["loss"] for i in q]),
                        intensity=np.array([i["intensity"] for i in q])))
    return out


class Reading:
    """One series of a pack, read as the proposal says: ion form and composition of every member."""

    def __init__(self, proposal, entry, series):
        self.series, self.form = series, entry["ion_form"]
        self.charge = 1 if series["polarity"] > 0 else -1
        self.added = adduct_counts(self.form)
        self.chains = {c["id"]: c for c in proposal["chains"]}
        self.fixed, self.order = proposal["sum_formula"]["fixed"], list(proposal["sum_formula"]["chains"])
        self.members = member_views(series)
        ref = next(m for m in self.members if m["id"] == entry["member"])
        for m in self.members:
            m["carbons"], m["bonds"] = entry["carbons"] + m["c"] - ref["c"], entry["double_bonds"] + m["db"] - ref["db"]
            m["calculated"] = self.whole_mass(m) if self.added is not None else float("nan")

    def whole_mass(self, m):
        """Calculated m/z of a member."""
        return chem.mass_of(add(self.fixed, self.added)) + m["carbons"] * chem.CH2 - m["bonds"] * chem.H2 - self.charge * chem.ELECTRON

    def ion_formula(self, item):
        """(element counts, chains) of the ion itself, also when the item is a loss."""
        if item["kind"] == "ion":
            return dict(item["fixed"]), tuple(sorted(item["chains"]))
        return add(self.fixed, self.added, {e: -n for e, n in item["fixed"].items()}), tuple(sorted(set(self.order) - set(item["chains"])))

    def compositions(self, chains, m):
        """(carbons, double bonds) that these chains can hold together in this member; the others must be able to take the rest."""
        return _compositions(tuple(self.span(c) for c in chains), tuple(self.span(c) for c in self.order if c not in chains), m["carbons"], m["bonds"])

    def span(self, c):
        x = self.chains[c]
        return tuple(x["carbons"]) + tuple(x["double_bonds"])

    def values(self, item, m):
        """(calculated values, compositions): m/z for an ion, mass for a loss. The chains of the item are open unless they are all or none."""
        base = chem.mass_of(item["fixed"]) - (self.charge * chem.ELECTRON if item["kind"] == "ion" else 0.0)
        s = self.compositions(tuple(item["chains"]), m)
        return base + s[:, 0] * chem.CH2 - s[:, 1] * chem.H2, s

    def limit(self, item, m, table=None):
        t = table or (L.FORMULA_LOSS if item["kind"] == "loss" else L.FORMULA_ION)
        v = m["loss"] if item["kind"] == "loss" else m["mz"]
        return L.tolerance(t, v, m["accuracy"], m["precursor"] if item["kind"] == "loss" else None)

    def found(self, item, m, displaced=0.0, least=L.TRACK_PEAK, wide=True):
        """[(error in Da, intensity, (carbons, double bonds))] of the ions of a member that fit the item. wide: limit between members, not that of one formula."""
        v, s = self.values(item, m)
        q = m["loss"] if item["kind"] == "loss" else m["mz"]
        if not len(q) or not len(v):
            return []
        t = np.broadcast_to(self.limit(item, m, (L.LOSSES if item["kind"] == "loss" else L.MEMBERS) if wide else None), q.shape)
        e = q[None, :] - v[:, None] - displaced
        i, j = np.nonzero((np.abs(e) <= t[None, :]) & (m["intensity"] >= least)[None, :])
        return [(float(e[a, b]), float(m["intensity"][b]), (int(s[a, 0]), int(s[a, 1]))) for a, b in zip(i, j)]


@functools.lru_cache(65536)
def _compositions(some, rest, carbons, bonds):
    lo, hi = [sum(x[i] for x in some) for i in (0, 2)], [sum(x[i] for x in some) for i in (1, 3)]
    a, b = [sum(x[i] for x in rest) for i in (0, 2)], [sum(x[i] for x in rest) for i in (1, 3)]
    out = [(n, k) for n in range(lo[0], hi[0] + 1) for k in range(lo[1], hi[1] + 1) if a[0] <= carbons - n <= b[0] and a[1] <= bonds - k <= b[1] and (some or (n, k) == (0, 0))]
    return np.array(out, int).reshape(-1, 2)


def seen(r, item, displaced=0.0, least=L.TRACK_PEAK):
    """(share of the members, number, median error in Da, median limit in Da, median intensity, lowest and highest error) of an item in a series."""
    hits, limit = [], []
    for m in r.members:
        f = r.found(item, m, displaced, least)
        if f:
            hits.append(min(f, key=lambda x: abs(x[0])))
            v = np.median(m["loss"] if item["kind"] == "loss" else m["mz"]) if len(item["chains"]) not in (0, len(r.order)) else (r.values(item, m)[0][0])
            t = L.FORMULA_LOSS if item["kind"] == "loss" else L.FORMULA_ION
            limit.append(float(L.tolerance(t, v, m["accuracy"], m["precursor"] if item["kind"] == "loss" else None)))
    n = len(r.members)
    if not hits:
        return dict(share=0.0, members=0, of=n, error=None, limit=None, intensity=0.0, low=None, high=None)
    e = [h[0] for h in hits]
    return dict(share=len(hits) / n, members=len(hits), of=n, error=float(np.median(e)), limit=float(np.median(limit)), intensity=float(np.median([h[1] for h in hits])), low=min(e), high=max(e))


def is_chain(item):
    """Is this ion or loss without a named chain in truth a plain fatty chain (12 carbon atoms or more), and so no sign of a head group?"""
    f = {e: n for e, n in item["fixed"].items() if n}
    c, h, o = f.pop("C", 0), f.pop("H", 0), f.pop("O", 0)
    return not item["chains"] and c >= 12 and not f and o in (1, 2) and 2 * c - 13 <= h <= 2 * c + 1


def is_small(item):
    return item["kind"] == "loss" and not item["chains"] and chem.write_formula(item["fixed"]) in SMALL


def composition_share(r, items, displaced=0.0):
    """Share of the members whose chains are explained: all but one are seen, together they give the sum. items: ions or losses with exactly one chain, or all but one."""
    if len(r.order) == 1:
        items = [i for i in items if i["chains"] == r.order]
        return float(np.mean([any(r.found(i, m, displaced, L.CHAIN_PEAK) for i in items) for m in r.members]))
    by = {}
    for i in items:
        if len(i["chains"]) == 1:
            by.setdefault(i["chains"][0], []).append((i, False))
        elif len(i["chains"]) == len(r.order) - 1:
            by.setdefault((set(r.order) - set(i["chains"])).pop(), []).append((i, True))
    good = 0
    for m in r.members:
        have = {}
        for c in r.order:
            s = set()
            for i, rest in by.get(c, []):
                for _, _, (n, k) in r.found(i, m, displaced, L.CHAIN_PEAK):
                    s.add((m["carbons"] - n, m["bonds"] - k) if rest else (n, k))
            have[c] = {x for x in s if r.span(c)[0] <= x[0] <= r.span(c)[1] and r.span(c)[2] <= x[1] <= r.span(c)[3]}
        good += _fits(r, m, have)
    return good / len(r.members)


def _fits(r, m, have):
    """Is there one composition per chain, all but one of them seen, that add up to the member?"""
    k = len(r.order)
    for free in r.order:
        others = [c for c in r.order if c != free]
        if any(not have[c] for c in others):
            continue
        a, b, lo, hi = r.span(free)
        for x in itertools.islice(itertools.product(*[sorted(have[c]) for c in others]), 20000):
            n, d = m["carbons"] - sum(v[0] for v in x), m["bonds"] - sum(v[1] for v in x)
            if a <= n <= b and lo <= d <= hi:
                return True
    return k == 0


def explain_tracks(r, pieces, least=0.1):
    """Which main tracks of the series (median intensity >= least) does the structure explain? [(id, kind, value, intensity, explained)]."""
    out = []
    n_all, one = len(r.order), list(r.order)
    acc = "Orbitrap" if np.mean([m["accuracy"] == "Orbitrap" for m in r.members]) >= 0.5 else "TOF"
    prec = float(np.median([m["precursor"] for m in r.members]))
    no_chain, with_one, all_but_one, whole = [], [], [], []
    for (heavy, chains), (lo, hi) in pieces.table.items():
        base = {e: n for e, n in zip(X.HEAVY, heavy) if n}
        for w in range(X.WATER + 1):
            if base.get("O", 0) - w < 0:
                break
            f = dict(base, O=base.get("O", 0) - w)
            more = (0, 1) if r.charge > 0 else (-1, 0)
            for h in range(lo - 2 * w + more[0], hi - 2 * w + more[1] + 1):
                g = dict(f, H=h)
                if not chains and h >= 0:
                    no_chain.append(chem.mass_of(g) - r.charge * chem.ELECTRON)
                if len(chains) == 1:
                    with_one.append((chem.mass_of(g) - r.charge * chem.ELECTRON, chains[0]))
                if len(chains) == n_all:
                    whole.append(chem.mass_of(add(r.fixed, r.added)) - chem.mass_of(g))
                if len(chains) == n_all - 1 and n_all > 1:
                    all_but_one.append((chem.mass_of(add(r.fixed, r.added)) - chem.mass_of(g), (set(one) - set(chains)).pop()))
    def with_chain(targets):
        """All masses of a piece together with every composition of its open chain, sorted."""
        out = [np.zeros(0)]
        for c in r.order:
            n = np.arange(r.span(c)[0], r.span(c)[1] + 1) * chem.CH2
            k = np.arange(r.span(c)[2], r.span(c)[3] + 1) * chem.H2
            b = np.unique(np.array([v for v, x in targets if x == c], float))
            out.append((b[:, None, None] + n[None, :, None] - k[None, None, :]).ravel())
        return np.sort(np.concatenate(out))
    no_chain, whole = np.sort(np.array(no_chain, float)), np.sort(np.array(whole, float))
    with_one, all_but_one = with_chain(with_one), with_chain(all_but_one)

    def near(v, targets, t):
        k = np.searchsorted(targets, v - t)
        return k < len(targets) and targets[k] <= v + t
    s = r.series
    ti = lambda v: float(L.tolerance(L.MEMBERS, v, acc))  # noqa: E731  wider than for a formula: the question is whether the structure can give the ion at all
    tl = lambda v: float(L.tolerance(L.LOSSES, v, acc, prec))  # noqa: E731
    metals = [chem.ATOM[e] - chem.ATOM["H"] for e in X.METALS if (r.added or {}).get(e)]
    for x in s["constant"]:
        if x["intensity"] >= least:
            v = x["mz"]
            ok = any(near(v - d, no_chain, ti(v)) or near(v - d, with_one, ti(v)) for d in [0.0, *metals])
            out.append((x["id"], "ion", v, x["intensity"], bool(ok)))
    for x in s["whole"]:
        if x["intensity"] >= least:
            v = x["loss"]
            ok = any(near(v + d, whole, tl(v)) or near(v + d, all_but_one, tl(v)) for d in [0.0, *metals])
            out.append((x["id"], "loss", v, x["intensity"], bool(ok)))
    for x in s["one_chain"]:
        if x["intensity"] >= least:
            hub = max(x["positions"], key=lambda p: (len(p["members"]), p["intensity"]))
            ok = any(near(hub["mz"] - d, with_one, ti(hub["mz"])) for d in [0.0, *metals])
            for m in r.members:
                if ok:
                    break
                if m["id"] in hub["members"]:
                    k = m["calculated"] - hub["mz"]
                    ok = any(near(k + d, all_but_one, tl(k)) for d in [0.0, *metals])
            out.append((x["id"], "ion", hub["mz"], x["intensity"], bool(ok)))
    return out
