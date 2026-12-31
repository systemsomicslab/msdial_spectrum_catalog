"""The consensus MS/MS of a member, and the ions of a series: constant, moving with one chain, moving with the whole lipid."""
from __future__ import annotations

from collections import Counter
import math

import numpy as np

from . import chem, limits as L


def merge(m, w, owner, tol, need):
    """Groups of peaks that are one ion in several spectra: list of index arrays, one peak per owner (its strongest), at least `need` owners.

    The strongest peak that is left opens a group; the window is laid once more around the median of the group. tol: Da per peak."""
    order = np.argsort(m, kind="stable")
    sm, st = m[order], tol[order]
    widest = float(tol.max()) if len(tol) else 0.0
    free = np.ones(len(m), bool)
    out = []

    def window(x):
        a, b = np.searchsorted(sm, x - widest), np.searchsorted(sm, x + widest, side="right")
        k = order[a:b][np.abs(sm[a:b] - x) <= st[a:b]]
        return k[free[k]]

    def strongest(k):
        k = k[np.lexsort((m[k], -w[k], owner[k]))]
        return k[np.r_[True, np.diff(owner[k]) != 0]] if len(k) else k
    for a in np.lexsort((m, -w)):
        if not free[a]:
            continue
        k = window(m[a])
        again = window(float(np.median(m[strongest(k)])))
        if a in again:
            k = again
        g = strongest(k)
        free[k] = False
        if len(g) >= need:
            out.append(g)
    return out


def clean(mz, intensity, precursor):
    """(m/z, share of the strongest fragment) of the fragments, and the share that is left of the precursor."""
    mz, intensity = np.asarray(mz, float), np.asarray(intensity, float)
    k = mz < precursor - L.BELOW_PRECURSOR
    top = float(intensity[k].max()) if k.any() else 0.0
    near = np.abs(mz - precursor) <= max(0.01, 2e-5 * precursor)
    left = float(intensity[near].max()) if near.any() else 0.0
    if top <= 0:
        return np.zeros(0), np.zeros(0), None
    k &= intensity >= L.LEAST_PEAK * top
    return mz[k], intensity[k] / top, left / top


def consensus(rows):
    """rows: list of dict(mz, it, precursor, cls, study, dia). Returns dict(spectra_used, acquisition, precursor_left, ions) or None without fragments."""
    dda = [r for r in rows if not r["dia"]]
    parts, left = [], []
    for used in ([dda] if len(dda) >= L.DDA_IS_ENOUGH else []) + [rows]:
        for r in used:
            m, w, p = clean(r["mz"], r["it"], r["precursor"])
            if len(m):
                parts.append((m, w, r))
                left.append(p)
        if parts:
            break
    if not parts:
        return None
    n = len(parts)
    m = np.concatenate([x[0] for x in parts])
    w = np.concatenate([x[1] for x in parts])
    own = np.repeat(np.arange(n), [len(x[0]) for x in parts])
    cls = np.array([L.accuracy(x[2]["cls"]) for x in parts])
    prec = np.array([x[2]["precursor"] for x in parts])
    study = np.array([x[2]["study"] for x in parts], dtype=object)
    ions = []
    for g in merge(m, w, own, L.tolerance(L.SPECTRA, m, cls[own]), max(1, math.ceil(L.SHARE_OF_SPECTRA * n))):
        s = study[own[g]]
        by = [g[s == x] for x in sorted(set(s))]
        mz, loss, it = [np.array([np.median(v[k]) for k in by]) for v in (m, prec[own] - m, w)]          # one value per study
        ions.append(dict(mz=float(np.median(mz)), mz_low=float(mz.min()), mz_high=float(mz.max()), loss=float(np.median(loss)), intensity=float(np.median(it)), intensity_low=float(it.min()),
                         intensity_high=float(it.max()), share=len(g) / n, studies=len(by)))
    ions.sort(key=lambda x: x["mz"])
    kinds = {r["dia"] for _, _, r in parts}
    return dict(spectra_used=n, acquisition="both" if len(kinds) == 2 else "data independent" if True in kinds else "data dependent", accuracy="Orbitrap" if (cls == "Orbitrap").mean() >= 0.5 else "TOF",
                precursor_left=float(np.median(left)), ions=ions)


def chain_candidates(polarity, mz, loss, precursor, accuracy, displaced=0.0):
    """Every fatty chain whose ion or loss fits, by mass alone."""
    out = []
    for kind, is_loss, targets, names in chem.CHAIN_IONS[polarity]:
        value = loss if is_loss else mz
        tol = float(L.tolerance(L.FORMULA_LOSS if is_loss else L.FORMULA_ION, value, accuracy, precursor if is_loss else None))
        for i in np.flatnonzero(np.abs(targets + displaced - value) <= tol):
            out.append(dict(type=kind, chain=names[i], error_mda=round(float(value - targets[i] - displaced) * 1000, 2)))
    return out


def chain_level(members, polarity):
    """Share of the members with a chain ion (>= 5 %), at the true masses and at displaced ones."""
    def share(d):
        return float(np.mean([any(chain_candidates(polarity, i["mz"], i["loss"], x["precursor"], x["accuracy"], d) for i in x["ions"] if i["intensity"] >= L.CHAIN_PEAK) for x in members]))
    by_chance = [share(d) for d in chem.DISPLACED]
    return dict(share=share(0.0), by_chance=float(np.mean(by_chance)), by_chance_highest=max(by_chance))


def track_level(members):
    """Number of one_chain tracks at the displaced lattices. Works on copies: no ion gets a tag."""
    n = [len(tracks([dict(x, ions=[{k: y[k] for k in ("mz", "loss", "intensity")} for y in x["ions"]]) for x in members], d, name=False)["one_chain"]) for d in chem.DISPLACED]
    return dict(tracks=float(np.mean(n)), tracks_highest=max(n))


def _steps(d, displaced):
    """Nearest point n x CH2 + k x H2 to every difference: (n, k, distance). displaced (Da) is added to every step but none, away from 0."""
    n, k = [x.ravel() for x in np.meshgrid(np.arange(-L.CARBON_STEPS, L.CARBON_STEPS + 1), np.arange(-L.HYDROGEN_STEPS, L.HYDROGEN_STEPS + 1), indexing="ij")]
    p = n * chem.CH2 + k * chem.H2
    p = p + np.sign(p) * displaced
    o = np.argsort(p, kind="stable")
    n, k, p = n[o], k[o], p[o]
    at = np.clip(np.searchsorted(p, d), 1, len(p) - 1)
    at = np.where(np.abs(p[at - 1] - d) <= np.abs(p[at] - d), at - 1, at)
    return n[at], k[at], np.abs(p[at] - d)


def _components(m, tol, displaced):
    """Components of the ions that differ by steps of the lattice; offsets (carbon, H2) to the lightest ion of each."""
    n, k, e = _steps(m[:, None] - m[None, :], displaced)
    link = e <= np.maximum(tol[:, None], tol[None, :])
    lab, c, h = np.full(len(m), -1), np.zeros(len(m), int), np.zeros(len(m), int)
    for q, s in enumerate(np.argsort(m, kind="stable")):
        if lab[s] >= 0:
            continue
        lab[s] = s
        todo = [s]
        while todo:
            x = todo.pop(0)
            for y in np.flatnonzero(link[:, x] & (lab < 0)):
                lab[y], c[y], h[y] = s, c[x] + n[y, x], h[x] + k[y, x]
                todo.append(y)
    return lab, c, h


def _star(ions, m, w, tol, own, c, h, displaced):
    """The ions of one component whose positions all fit the most common one, and the ions left over. A chain of small steps alone may drift off the lattice."""
    at = {}
    for x in ions:
        at.setdefault((c[x], h[x]), []).append(x)
    middle = {p: float(np.median(m[g])) for p, g in at.items()}
    hub = max(at, key=lambda p: (len({own[x] for x in at[p]}), float(np.median(w[at[p]])), -p[0], -p[1]))
    keep = []
    for p, g in at.items():
        d = (p[0] - hub[0]) * chem.CH2 + (p[1] - hub[1]) * chem.H2
        if p == hub or abs(middle[p] - middle[hub] - d - np.sign(d) * displaced) <= max(np.median(tol[g]), np.median(tol[at[hub]])):
            keep.append(p)
    inside = sorted(x for p in keep for x in at[p])
    outside = len({own[x] for p in keep if p != hub for x in at[p]})
    return (np.array(inside), outside), np.array(sorted(set(ions.tolist()) - set(inside)), int)


def tracks(members, displaced=0.0, name=True):
    """members: list of dict(id, c, db, precursor, accuracy, ions). Ions get the key `track`. Returns dict(constant, whole, one_chain).

    constant: the same m/z in >= 60 % of the members; whole: the same loss (the ion moves with the whole lipid); one_chain: ions >= 5 % on one lattice n x CH2 + k x H2,
    in >= 60 % of the members, with >= 1/3 of the members (and three) outside the most common position, whose positions that are not constant are seen in >= 3 members.
    displaced (Da) is added to every step of the lattice: the chance level of one_chain. name=False: no formulas, only counted."""
    out = dict(constant=[], whole=[], one_chain=[])
    refs = [(i, j) for i, x in enumerate(members) for j, y in enumerate(x["ions"]) if y["intensity"] >= L.TRACK_PEAK]
    if not refs:
        return out
    ion = [members[i]["ions"][j] for i, j in refs]
    own = np.array([i for i, _ in refs])
    m, loss, w = [np.array([y[k] for y in ion]) for k in ("mz", "loss", "intensity")]
    prec, cls = np.array([members[i]["precursor"] for i in own]), np.array([members[i]["accuracy"] for i in own])
    need = max(L.LEAST_MEMBERS, math.ceil(L.SHARE_OF_MEMBERS * len(members) - 1e-9))
    polarity = members[0]["polarity"]
    tag = np.full(len(m), "", dtype=object)

    def add(kind, letter, g, extra):
        x = dict(id="%s%d" % (letter, len(out[kind]) + 1), members=[members[i]["id"] for i in sorted(set(own[g]))], share_of_members=len(set(own[g])) / len(members), intensity=float(np.median(w[g])), **extra)
        out[kind].append(x)
        tag[g] = x["id"]
    acc = lambda g: "Orbitrap" if (cls[g] == "Orbitrap").mean() >= 0.5 else "TOF"  # noqa: E731
    tm = L.tolerance(L.MEMBERS, m, cls)
    for g in sorted(merge(m, w, own, tm, need), key=lambda g: -np.median(w[g])):
        v = float(np.median(m[g]))
        tol = float(L.tolerance(L.FORMULA_ION, v, acc(g)))
        f = chem.formulas(v, tol, "ion", polarity) if name else []
        add("constant", "K", g, dict(mz=v, mz_low=float(m[g].min()), mz_high=float(m[g].max()), formulas=dict(tolerance_mda=round(tol * 1000, 2), count=len(f), complete=len(f) <= L.PRINTED_FORMULAS, list=f[:L.PRINTED_FORMULAS]),
                                     chains=chain_candidates(polarity, v, -1.0, float(np.median(prec[g])), acc(g))))
    free = np.flatnonzero(tag == "")
    if len(free):
        tl = L.tolerance(L.LOSSES, loss[free], cls[free], prec[free])
        for g in sorted(merge(loss[free], w[free], own[free], tl, need), key=lambda g: -np.median(w[free[g]])):
            g = free[g]
            v = float(np.median(loss[g]))
            tol = float(L.tolerance(L.FORMULA_LOSS, v, acc(g), float(np.median(prec[g]))))
            f = chem.formulas(v, tol, "loss", polarity) if name else []
            add("whole", "W", g, dict(loss=v, loss_low=float(loss[g].min()), loss_high=float(loss[g].max()), formulas=dict(tolerance_mda=round(tol * 1000, 2), count=len(f), complete=len(f) <= L.PRINTED_FORMULAS, list=f[:L.PRINTED_FORMULAS]),
                                      small_loss=chem.small_losses(v, tol), chains=chain_candidates(polarity, -1.0, v, float(np.median(prec[g])), acc(g))))
    k = np.flatnonzero((w >= L.CHAIN_PEAK) & ~np.array([t.startswith("W") for t in tag]))
    if len(k):
        lab, c, h = _components(m[k], tm[k], displaced)
        found = []
        for s in np.unique(lab):
            rest = np.flatnonzero(lab == s)
            while len(rest) >= 2:
                g, rest = _star(rest, m[k], w[k], tm[k], own[k], c, h, displaced)
                seen, moving = {own[k[x]] for x in g[0]}, {own[k[x]] for x in g[0] if tag[k[x]] == ""}
                if len(seen) >= need and len(moving) >= L.LEAST_MEMBERS and g[1] >= max(L.LEAST_MEMBERS, math.ceil(L.OUTSIDE * len(members) - 1e-9)):
                    found.append((g[0], list(zip(c[g[0]].tolist(), h[g[0]].tolist()))))
        for g, place in sorted(found, key=lambda x: (-len(set(own[k[x[0]]])), -np.median(w[k[x[0]]]))):
            at = []
            for p in sorted(set(place), key=lambda p: p[0] * chem.CH2 + p[1] * chem.H2):
                q = k[g[[x == p for x in place]]]
                v, pr = float(np.median(m[q])), float(np.median(prec[q]))
                at.append(dict(c=int(p[0]), db=int(-p[1]), mz=v, intensity=float(np.median(w[q])), members=[members[i]["id"] for i in sorted(set(own[q]))], constant_too=sorted({t for t in tag[q] if t}),
                               chains=chain_candidates(polarity, v, -1.0, pr, acc(q))))
            kinds = Counter(t for x in k[g] for t in {y["type"] for y in chain_candidates(polarity, m[x], loss[x], prec[x], cls[x])})          # ion by ion, so that the loss of a chain counts too
            i = "C%d" % (len(out["one_chain"]) + 1)
            out["one_chain"].append(dict(id=i, members=[members[x]["id"] for x in sorted(set(own[k[g]]))], share_of_members=len(set(own[k[g]])) / len(members), intensity=float(np.median(w[k[g]])),
                                         positions=at, chain_types=[dict(type=t, share_of_ions=n / len(g)) for t, n in sorted(kinds.items(), key=lambda x: (-x[1], x[0])) if n >= L.SHARE_OF_A_TYPE * len(g)]))
            q = k[g]
            tag[q[[t == "" for t in tag[q]]]] = i
    for y, t in zip(ion, tag):
        if t:
            y["track"] = str(t)
    return out
