"""One evidence pack: everything is computed from the rows of the studies that the policy allows."""
from __future__ import annotations

import collections
import hashlib
import json

import numpy as np
import pandas as pd

from . import evidence as E, files, limits as L, spectra as S
from .licences import strictest

NAME = "lipid-evidence-pack/2"


class Sources:
    """The list of sources of a pack, and the stamp (from, licence) of every item."""

    def __init__(self, rows):
        self.list, self.of = [], {}
        for i, (study, g) in enumerate(rows.groupby("study", sort=True), 1):
            x = g.iloc[0]
            self.of[study] = "S%d" % i
            self.list.append(dict(id="S%d" % i, kind="study", accession=str(study), repository=str(x.repository), licence_text=str(x.licence_text), licence=str(x.licence), spectra=int(len(g))))

    def other(self, key, kind, name, licence="private"):
        """A source that is not one of the studies of the members."""
        if key not in self.of:
            letter = {"study": "S", "lipid_rules": "R", "private_library": "L", "public_database": "S"}[kind]
            i = "%s%d" % (letter, 1 + sum(x["id"][0] == letter for x in self.list))
            self.of[key] = i
            self.list.append(dict(id=i, kind=kind, licence=licence, **name))
        return self.of[key]

    def stamp(self, keys):
        ids = {self.of[k] for k in keys}
        return dict([("from", sorted(ids, key=lambda x: (x[0] != "S", x[0], int(x[1:])))), ("licence", strictest(x["licence"] for x in self.list if x["id"] in ids))])


def pack_id(rows):
    """Checksum of the members (run and alignment ID) of the whole family, so that both forms have the same."""
    return "P" + hashlib.sha256("\n".join(sorted(f"{a}:{b}" for a, b in zip(rows.unit_key, rows.alignment_id))).encode()).hexdigest()[:12]


def rounded(x):
    """Numbers of a pack: 5 decimals, plain types."""
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rounded(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return round(float(x), 5) if np.isfinite(x) else None
    return x


def dump(pack):
    return files.json_text(pack)


def checksum(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def median3(by_study):
    v = np.array([x for x in by_study if np.isfinite(x)])
    return (E.number(np.median(v)), E.number(v.min()), E.number(v.max())) if len(v) else (None, None, None)


def _member(g, name, c0, u0, policy, src):
    """One composition. g: its rows."""
    x = g.iloc[0]
    by = g.groupby("study", sort=True)
    mz, lo, hi = median3(by.precursor.median())
    rt = median3(by.rt.median())
    ms2 = S.consensus([dict(mz=m[0] / f, it=m[1], precursor=p, cls=c, study=s, dia=bool(d)) for m, f, p, c, s, d in zip(g.peaks, g.factor, g.precursor, g.cls, g.study, g.dia)])
    rows = g.to_dict("records")
    out = dict(id=name, c=int(x.c - c0), db=int(u0 - x.u), precursor_mz=mz, precursor_mz_low=lo, precursor_mz_high=hi, accuracy="Orbitrap" if (g.cls == "Orbitrap").mean() >= 0.5 else "TOF",
               spectra=len(g), studies=int(g.study.nunique()), rt_median=rt[0], rt_low=rt[1], rt_high=rt[2], isotopes=E.isotopes(rows), charge=E.charge(rows), blank=E.blank(rows), two_below=dict(spectra=len(g), looks_like_m2=int(g.two_below.sum())), ms2=ms2)
    if policy.form == "local":
        out["links"] = [dict(unit_key=a, alignment_id=int(b), node=int(c)) for a, b, c in sorted(zip(g.unit_key, g.alignment_id, g.node))]
    out.update(src.stamp(by.groups))
    return out


def build(families, family, policy, hidden=()):
    """(pack, None) or (None, why it cannot be made). hidden: classes whose names are left out of the neighbours (a positive control)."""
    every = families.rows[families.rows.family == family]
    rows = every[every.licence.isin(policy.licences)].copy()
    if not len(rows):
        return None, "no study is allowed"
    rows["factor"] = 1 + rows["shift"] * 1e-6 if policy.run_shift else 1.0
    rows["precursor"] = rows.mz_raw / rows.factor
    parts = []
    for (p, s), g in sorted(rows.groupby(["polarity", "series"]), key=lambda x: (-x[0][0], x[0][1])):
        with_ions = g.groupby(["c", "u"]).filter(lambda q: any(len(S.clean(m[0] / f, m[1], v)[0]) for m, f, v in zip(q.peaks, q.factor, q.precursor)))
        if len(with_ions) and with_ions.groupby(["c", "u"]).ngroups >= L.LEAST_COMPOSITIONS and with_ions.c.nunique() >= L.LEAST_CARBONS:
            parts.append((int(p), with_ions))
    if not parts:
        return None, "no series keeps %d compositions" % L.LEAST_COMPOSITIONS
    rows = pd.concat([g for _, g in parts])
    src = Sources(rows)
    series, member_of, related = [], collections.defaultdict(set), {}
    for i, (p, g) in enumerate(parts, 1):
        sid = "s%d" % i
        order = g.groupby(["c", "u"]).precursor.median().sort_values(kind="stable")
        c0, u0 = order.index[0]
        name = {k: "%sm%d" % (sid, j) for j, k in enumerate(order.index, 1)}
        members = [_member(g[(g.c == c) & (g.u == u)], name[(c, u)], c0, u0, policy, src) for c, u in order.index]
        g = g.assign(member=[name[k] for k in zip(g.c, g.u)], c=g.c - c0, db=u0 - g.u, mz=g.precursor, accuracy=[L.accuracy(x) for x in g.cls], adduct=g.adduct.where(g.unnamed, ""))
        for n, m in zip(g.node, g.member):
            member_of[n].add(m)
        parts[i - 1] = (p, g)
        view = [dict(id=x["id"], c=x["c"], db=x["db"], precursor=x["precursor_mz"], accuracy=x["ms2"]["accuracy"], polarity=p, ions=x["ms2"]["ions"]) for x in members]
        by_chance = S.track_level(view)
        t = S.tracks(view)
        for x in members:
            x["ms2"].pop("accuracy")
        sources_of = {x["id"]: sorted(set(g.study[g.member == x["id"]])) for x in members}
        for kind in t.values():
            for x in kind:
                x.update(src.stamp({s for m in x["members"] for s in sources_of[m]}))
        level = S.chain_level(view, p)
        found = [dict(member=x["id"], mz=y["mz"], loss=y["loss"], intensity=y["intensity"], candidates=c) for x in view for y in x["ions"] if y["intensity"] >= L.CHAIN_PEAK
                 for c in [S.chain_candidates(p, y["mz"], y["loss"], x["precursor"], x["accuracy"])] if c]
        rec = g[["member", "run", "study", "partner_tested", "partner_hits", "adduct", "c", "db", "rt", "hilic", "mz", "accuracy", "run_ppm", "run_spread"]].to_dict("records")
        ret = E.retention(rec)
        used = ret.pop("studies")
        if "example" in ret:
            ret["example"] = dict(source=src.of[ret["example"].pop("study")], **ret["example"])
        everything = src.stamp(set(g.study))
        series.append(dict(id=sid, polarity=p, compositions=len(members), carbon_numbers=int(g.c.nunique()), members=members, **t, one_chain_by_chance=by_chance,
                           chain_ions=dict(share_of_members=level["share"], by_chance=level["by_chance"], by_chance_highest=level["by_chance_highest"], ions=found, **everything),
                           ion_form=dict(E.ion_forms(rec, p), **everything), ms2_masses=dict(E.ms2_masses(rec), **everything), retention=dict(ret, **src.stamp(used or set(g.study))), **everything))
        related[sid] = (p, rec)
    whole = src.stamp(set(rows.study))
    blanks = [x["blank"]["status"] for s in series for x in s["members"]]
    tested, bad = sum(b != "not tested" for b in blanks), sum(b == "at blank level" for b in blanks)
    rec = rows[["study", "organisms", "sample_types", "chromatography", "maker", "instrument", "energy"]].to_dict("records")
    links = []
    for x in E.relations(related):
        x.update(src.stamp(x.pop("studies")))
        links.append(x)
    out = dict(schema=NAME, form=policy.form, pack_id=pack_id(every), policy=policy.written(), limits=json.loads(json.dumps(L.written())), sources=src.list,
               family=dict(series=len(series), members=len(blanks), spectra=len(rows), studies=int(rows.study.nunique()), polarities=sorted({p for p, _ in parts}, reverse=True), **whole),
               series=series, relations=links)
    if policy.rule_names or policy.form == "local":
        out["neighbours"] = _neighbours(families, member_of, policy, hidden, src)
    if policy.form == "local":
        out["in_silico"] = _in_silico(parts, src)
    words = lambda k: E.count_words(rec, k)  # noqa: E731
    out["occurrence"] = dict(organisms=words("organisms"), sample_types=words("sample_types"), chromatography=words("chromatography"), makers=words("maker"), instruments=words("instrument"), energies=E.energies(rec), **whole)
    out["blank"] = dict(status="not tested" if not tested else "at blank level" if bad == tested else "mixed" if bad else "above blank", members_tested=tested, members_at_blank_level=bad, members=len(blanks), **whole)
    if policy.form == "local" and len(families.table) and family in families.table.index:
        t = families.table.loc[family]
        val = lambda k: None if k not in t or t[k] is None or t[k] != t[k] else t[k]  # noqa: E731
        out["series_step"] = dict(rank=val("rank"), points=val("points"), band=val("band"), strict=bool(t["strict"]), wide=bool(t["wide"]), blank_status=val("blank_status"), false_share=val("false_share"),
                                  false_share_low=val("false_share_low"), false_share_high=val("false_share_high"), nearest_class=val("nearest_class"), nearest_share=val("nearest_share"),
                                  nearest_score=val("nearest_score"), **src.stamp(_library(src)))
    return rounded(out), None


def _library(src):
    src.other("library", "private_library", dict(name="library of the runs"))
    return ["library"]


def _neighbours(families, member_of, policy, hidden, src):
    e = families.pairs[families.pairs.node.isin(set(member_of))]
    known = families.studies
    ok = lambda s: known[s]["licence"] in policy.licences  # noqa: E731
    out, names = [], collections.defaultdict(collections.Counter)
    for x in e.itertuples():
        # "named: ..." stands for a rule name without a chain: the name of one species, which only the local form may hold
        if x.cls in hidden or (policy.form == "shareable" and (x.kind != "lipid_rule" or x.cls.startswith("named"))) or not (ok(x.study_a) and ok(x.study_b)):
            continue
        # the name rests on the neighbour's own spectrum, or on the first allowed study that gave it
        naming = [] if x.kind != "lipid_rule" or x.study_b in x.naming else [s for s in x.naming if ok(s)][:1]
        if x.kind == "lipid_rule" and x.study_b not in x.naming and not naming:
            continue
        for m in sorted(member_of[x.node]):
            out.append(dict(member=m, cls=x.cls, kind=x.kind, cosine=x.cosine, matched=x.matched, adduct=x.adduct, studies=sorted({x.study_a, x.study_b, *naming})))
            names[(x.kind, x.cls)][x.name] += 1
    rows = E.neighbours(out)
    lipid = {(x.kind, x.cls): x.lipid for x in e.itertuples()}
    for r in rows:
        k = (r["kind"], r["compound_class"])
        keys = set(r.pop("studies"))
        for s in sorted(keys):          # the order of a set of texts changes from run to run, and with it the ids of the sources
            if s not in src.of:
                src.other(s, "study", dict(accession=str(s), repository=known[s]["repository"], licence_text=known[s]["licence_text"], spectra=0), known[s]["licence"])
        if r["kind"] == "lipid_rule":
            src.other("rules", "lipid_rules", dict(name="lipid rules of MS-DIAL; the list of molecules comes from a private library"), "private")
            keys.add("rules")
        else:
            keys |= set(_library(src))
        if not lipid[k]:
            r["supports"] = "grouping only"
        if policy.form == "local":
            r["names"] = [n for n, _ in sorted(names[k].items(), key=lambda v: (-v[1], v[0]))[:5]]
        r.update(src.stamp(keys))
    return rows


def _in_silico(parts, src):
    by = collections.defaultdict(list)
    for _, g in parts:
        q = g[(g.tier == "silico") & (g.fit == "yes")]
        for n, o, m, s in zip(q.name, q.ontology, q.member, q.study):
            by[(n, o)].append((m, s))
    out = [dict(name=n, compound_class=o, members=sorted({m for m, _ in v}), spectra=len(v), **src.stamp(_library(src) + sorted({s for _, s in v}))) for (n, o), v in by.items()]
    return sorted(out, key=lambda x: (-len(x["members"]), -x["spectra"], x["name"]))[:20]
