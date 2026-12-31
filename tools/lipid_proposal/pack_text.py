"""An evidence pack as compact text for a reader, without the overhead of JSON.

  python tools/lipid_proposal/pack_text.py PACK.json [--out FOLDER]

Every fact of a shareable pack is in the text. What differs from the pack: m/z and losses have 4 decimals (0.1 mDa; the limits begin at 1.5 mDa), intensities are given in percent with 3
digits, and four things that follow from others are not repeated: the name of the format, the licence of an item (the strictest of its sources), a range that has no width, and the letters of the
series in the number of a member. A part of a pack that this program does not know is an error, never left out in silence. The words of the text are explained in the prompt (prompts/)."""
from __future__ import annotations

import argparse
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import files  # noqa: E402

NAME = "lipid-pack-text/1"
TOP = {"schema", "form", "pack_id", "policy", "limits", "sources", "family", "series", "relations", "occurrence", "blank"}


def _n(x, digits=4):
    """A number without zeros at its end; '-' for none."""
    if x is None:
        return "-"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    t = f"{x:.{digits}f}"
    t = t.rstrip("0").rstrip(".") if "." in t else t
    return "0" if t in ("-0", "") else t


def _mz(x):
    return "-" if x is None else f"{x:.4f}"


def _pc(x):
    """A share as percent with 3 digits."""
    return "-" if x is None else f"{100 * x:.3g}" if x < 0.9995 else _n(100 * x, 1)


def _range(mid, low, high, f=_mz):
    a, b = f(low), f(high)
    return "" if a == b == f(mid) else f"({a}..{b})"


def _only(x, keys, where):
    """Stops at a key that the layout would drop."""
    more = set(x) - set(keys)
    if more:
        raise ValueError(f"{where}: no layout for {sorted(more)}")
    return x


def _from(x, every):
    return "all" if x["from"] == every else " ".join(x["from"])


def _members(ids, sid, n):
    """Numbers of the members of one series: '1-4 7', or 'all'."""
    k = [int(i[len(sid) + 1:]) for i in ids if i.startswith(sid + "m")]
    if len(k) != len(ids):
        return " ".join(ids)
    if k == list(range(1, n + 1)):
        return "all"
    out, i = [], 0
    while i < len(k):
        j = i
        while j + 1 < len(k) and k[j + 1] == k[j] + 1:
            j += 1
        out.append(str(k[i]) if i == j else f"{k[i]}-{k[j]}" if j > i + 1 else f"{k[i]} {k[j]}")
        i = j + 1
    return " ".join(out)


def _chains(q):
    return "; ".join("%s %s %s" % (_only(c, ("type", "chain", "error_mda"), "chain")["type"], c["chain"], _n(c["error_mda"], 2)) for c in q)


def _formulas(f):
    _only(f, ("tolerance_mda", "count", "complete", "list"), "formulas")
    cut = "" if f["complete"] else ", LIST CUT"
    return "formulas within %s mDa: %d%s: %s" % (_n(f["tolerance_mda"], 2), f["count"], cut, "; ".join("%s %s %s" % (_only(q, ("formula", "error_mda", "dbe"), "formula")["formula"], _n(q["error_mda"], 2), _n(q["dbe"], 1)) for q in f["list"]))


def _flat(x, at=""):
    """'name value' of nested limits."""
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _flat(v, f"{at} {k}".strip())
    else:
        yield f"{at} {'/'.join(_n(v, 5) for v in x) if isinstance(x, (list, tuple)) else _n(x, 5)}"


def _named(q):
    return "; ".join(" ".join([str(x["name"]), "[" + ", ".join(f"{k} {v}" for k, v in x.items() if k != "name") + "]"]) for x in q) or "-"


def _member(m, sid, every):
    _only(m, ("id", "c", "db", "precursor_mz", "precursor_mz_low", "precursor_mz_high", "accuracy", "spectra", "studies", "rt_median", "rt_low", "rt_high", "isotopes", "charge", "blank", "two_below", "ms2", "from", "licence"), "member")
    i = m["isotopes"]
    iso = "-" if i is None else "%s %s %s %s" % (_n(_only(i, ("m1", "m2", "spectra", "carbons_from_m1"), "isotopes")["m1"]), _n(i["m2"]), _n(i["carbons_from_m1"], 1), i["spectra"])
    b, c, t = _only(m["blank"], ("status", "spectra", "median_ratio", "share_at_blank_level"), "blank"), _only(m["charge"], ("spectra", "spectra_with_a_sign_of_more_than_one"), "charge"), _only(m["two_below"], ("spectra", "looks_like_m2"), "two_below")
    return " | ".join([m["id"], f"{m['c']:+d}", f"{m['db']:+d}", _mz(m["precursor_mz"]) + _range(m["precursor_mz"], m["precursor_mz_low"], m["precursor_mz_high"]), m["accuracy"], f"{m['spectra']}/{m['studies']}",
                       _n(m["rt_median"], 3) + _range(m["rt_median"], m["rt_low"], m["rt_high"], lambda v: _n(v, 3)), iso, f"{c['spectra_with_a_sign_of_more_than_one']}/{c['spectra']}",
                       "%s %s %s %s" % (b["status"], b["spectra"], _n(b["median_ratio"], 3), _n(b["share_at_blank_level"], 3)), f"{t['looks_like_m2']}/{t['spectra']}", _from(m, every)])


def _spectrum(m):
    x = _only(m["ms2"], ("spectra_used", "acquisition", "precursor_left", "ions"), "ms2")
    out = [f"MS2 {m['id']} | precursor {_mz(m['precursor_mz'])} | {x['spectra_used']} spectra, {x['acquisition']} | precursor left {_n(x['precursor_left'], 4)}"]
    for i in x["ions"]:
        _only(i, ("mz", "mz_low", "mz_high", "loss", "intensity", "intensity_low", "intensity_high", "share", "studies", "track"), "ion")
        out.append(" ".join([_mz(i["mz"]) + _range(i["mz"], i["mz_low"], i["mz_high"]), _mz(i["loss"]), _pc(i["intensity"]) + _range(i["intensity"], i["intensity_low"], i["intensity_high"], _pc), _pc(i["share"]), str(i["studies"])] + ([str(i["track"])] if i.get("track") else [])))
    return out


def _series(s, every):
    sid, n = s["id"], len(s["members"])
    _only(s, ("id", "polarity", "compositions", "carbon_numbers", "members", "constant", "whole", "one_chain", "one_chain_by_chance", "chain_ions", "ion_form", "ms2_masses", "retention", "from", "licence"), "series")
    who = lambda ids: _members(ids, sid, n)  # noqa: E731
    out = [f"## SERIES {sid} | {'positive' if s['polarity'] > 0 else 'negative'} ions | {s['compositions']} compositions, {s['carbon_numbers']} carbon numbers | from {_from(s, every)}"]
    e = _only(s["ms2_masses"], ("status", "members", "members_measured", "members_off", "runs", "runs_measured", "runs_off", "median_ppm", "low_ppm", "high_ppm", "from", "licence"), "ms2_masses")
    out.append("MS/MS MASSES %s | median error %s ppm (%s..%s) | runs %d, measured %d, off %d | members %d, measured %d, off %d | from %s" % (
        e["status"], _n(e["median_ppm"], 1), _n(e["low_ppm"], 1), _n(e["high_ppm"], 1), e["runs"], e["runs_measured"], e["runs_off"], e["members"], e["members_measured"], e["members_off"], _from(e, every)))
    f = _only(s["ion_form"], ("partners", "forms_by_number_of_partners", "spectra", "spectra_with_a_partner_test", "given_by_msdial", "from", "licence"), "ion_form")
    out.append(f"ION FORM | {f['spectra_with_a_partner_test']} of {f['spectra']} spectra tested for a partner ion | from {_from(f, every)}" + ("" if f["partners"] else " | no partner found"))
    for q in f["partners"]:
        _only(q, ("difference", "this_and_partner", "members", "members_by_chance", "runs"), "partner")
        out.append("partner: this minus partner %s | (this, partner) = %s | %d members, by chance %s | %d runs" % (
            _mz(q["difference"]), " or ".join("(%s, %s)" % tuple(p) for p in q["this_and_partner"]), q["members"], _n(q["members_by_chance"], 2), q["runs"]))
    if f["forms_by_number_of_partners"]:
        out.append("forms by number of partners: " + "; ".join("%s %s" % (q["form"], q["partners"]) for q in f["forms_by_number_of_partners"]))
    if f["given_by_msdial"]:
        out.append("written by the software (also when nothing is known): " + "; ".join("%s %d" % (q["form"], q["spectra"]) for q in f["given_by_msdial"]))
    out += _retention(s["retention"], every)
    out.append("MEMBERS id | c | db | precursor m/z (range) | accuracy | spectra/studies | RT min (range) | M+1 M+2 carbons-from-M+1 spectra | signs of charge above one | blank: status spectra ratio share | looks like M+2 of another ion | from")
    out += [_member(m, sid, every) for m in s["members"]]
    for name, key in (("CONSTANT IONS (K)", "constant"), ("LOSSES OF THE WHOLE LIPID (W)", "whole")):
        out.append(name + ("" if s[key] else ": none"))
        for t in s[key]:
            v = "mz" if key == "constant" else "loss"
            _only(t, ("id", v, v + "_low", v + "_high", "members", "share_of_members", "intensity", "formulas", "chains", "from", "licence") + (("small_loss",) if key == "whole" else ()), key)
            out.append(" | ".join([t["id"], ("m/z " if key == "constant" else "loss ") + _mz(t[v]) + _range(t[v], t[v + "_low"], t[v + "_high"]), f"int {_pc(t['intensity'])}", f"in {_pc(t['share_of_members'])}%: {who(t['members'])}", _formulas(t["formulas"])]
                                  + (["COMMON SMALL LOSS " + ", ".join(t["small_loss"])] if t.get("small_loss") else []) + (["chain: " + _chains(t["chains"])] if t["chains"] else []) + [f"from {_from(t, every)}"]))
    by = _only(s["one_chain_by_chance"], ("tracks", "tracks_highest"), "one_chain_by_chance")
    out.append(f"IONS THAT MOVE WITH ONE CHAIN (C) | found: {len(s['one_chain'])} | at displaced spacings: mean {_n(by['tracks'], 2)}, highest {_n(by['tracks_highest'], 2)}")
    for t in s["one_chain"]:
        _only(t, ("id", "members", "share_of_members", "intensity", "positions", "chain_types", "from", "licence"), "one_chain")
        kinds = "; ".join("%s: %s" % (q["type"], ", ".join(f"{k} {_n(v, 3)}" for k, v in q.items() if k != "type")) for q in t["chain_types"])
        out.append(f"{t['id']} | int {_pc(t['intensity'])} | in {_pc(t['share_of_members'])}%: {who(t['members'])} | types that explain half of it: {kinds or '-'} | from {_from(t, every)}")
        for p in t["positions"]:
            _only(p, ("c", "db", "mz", "intensity", "members", "constant_too", "chains"), "position")
            out.append("  " + " | ".join([f"{p['c']:+d} {p['db']:+d}", _mz(p["mz"]), f"int {_pc(p['intensity'])}", "members " + who(p["members"])] + (["same as " + " ".join(p["constant_too"])] if p["constant_too"] else []) + ([_chains(p["chains"])] if p["chains"] else [])))
    c = _only(s["chain_ions"], ("share_of_members", "by_chance", "by_chance_highest", "ions", "from", "licence"), "chain_ions")
    out.append(f"CHAIN IONS | in {_pc(c['share_of_members'])}% of the members; at displaced masses {_pc(c['by_chance'])}% (highest {_pc(c['by_chance_highest'])}%) | from {_from(c, every)}")
    for i in c["ions"]:
        _only(i, ("member", "mz", "loss", "intensity", "candidates"), "chain ion")
        out.append(f"  {i['member']} {_mz(i['mz'])} {_mz(i['loss'])} {_pc(i['intensity'])} | {_chains(i['candidates'])}")
    out.append("SPECTRA: m/z(range) loss intensity%(range) %-of-spectra studies track")
    for m in s["members"]:
        out += _spectrum(m)
    return out


def _retention(r, every):
    _only(r, ("runs", "runs_left_out_hilic", "minutes_per_carbon", "minutes_per_double_bond", "carbons_per_double_bond", "r2", "runs_where_longer_is_later", "runs_where_unsaturated_is_earlier", "example", "from", "licence"), "retention")
    out = [f"RETENTION | {r['runs']} runs fitted, {r['runs_left_out_hilic']} HILIC runs left out | from {_from(r, every)}"]
    if r["runs"]:
        three = lambda q: "-" if q is None else "%s (%s..%s, %d runs)" % (_n(q["median"]), _n(q["low"]), _n(q["high"]), q["runs"])  # noqa: E731
        out.append("minutes per carbon %s | per double bond %s | carbons per double bond %s | r2 %s | longer later in %s runs, more unsaturated earlier in %s runs" % (
            three(r["minutes_per_carbon"]), three(r["minutes_per_double_bond"]), three(r["carbons_per_double_bond"]), three(r["r2"]), _n(r["runs_where_longer_is_later"]), _n(r["runs_where_unsaturated_is_earlier"])))
    if r.get("example"):
        e = _only(r["example"], ("source", "intercept", "per_carbon", "per_double_bond", "r2", "points"), "example")
        out.append("one run of %s: RT = %s + %s c + %s db, r2 %s; points (member c db RT): %s" % (e["source"], _n(e["intercept"]), _n(e["per_carbon"]), _n(e["per_double_bond"]), _n(e["r2"]),
                   "; ".join("%s %+d %+d %s" % (q["member"], q["c"], q["db"], _n(q["rt"], 3)) for q in e["points"])))
    return out


def lay(p):
    """The text of a shareable pack."""
    if p.get("form") != "shareable" or set(p) != TOP:
        raise ValueError(f"no layout for a pack of the form {p.get('form')} with {sorted(set(p) ^ TOP)}")
    f = _only(p["family"], ("series", "members", "spectra", "studies", "polarities", "from", "licence"), "family")
    every, q = f["from"], _only(p["policy"], ("licences", "rule_names", "run_shift"), "policy")
    out = [f"# PACK {p['pack_id']} | {f['series']} series, {f['members']} members, {f['spectra']} spectra, {f['studies']} studies | polarity {', '.join('%+d' % x for x in f['polarities'])}",
           f"policy: licence classes {', '.join(q['licences'])}; names given by lipid rules {_n(q['rule_names'])}; precursors corrected for the mass error of their run {_n(q['run_shift'])}",
           f"all sources = {' '.join(every)}", "SOURCES id | accession | repository | licence | class | spectra"]
    for s in p["sources"]:
        _only(s, ("id", "kind", "accession", "repository", "licence_text", "licence", "spectra"), "source")
        out.append(" | ".join(str(s.get(k, "-")) for k in ("id", "accession", "repository", "licence_text", "licence", "spectra")) + ("" if s["kind"] == "study" else " | " + s["kind"]))
    o = _only(p["occurrence"], ("organisms", "sample_types", "chromatography", "makers", "instruments", "energies", "from", "licence"), "occurrence")
    out.append(f"OCCURRENCE | from {_from(o, every)}")
    out += [f"{k.replace('_', ' ')}: {_named(o[k])}" for k in ("organisms", "sample_types", "chromatography", "makers", "instruments", "energies")]
    b = _only(p["blank"], ("status", "members_tested", "members_at_blank_level", "members", "from", "licence"), "blank")
    out.append(f"BLANK {b['status']} | {b['members_tested']} of {b['members']} members tested, {b['members_at_blank_level']} at blank level | from {_from(b, every)}")
    for s in p["series"]:
        out += _series(s, every)
    out.append("## RELATIONS BETWEEN SERIES" + ("" if p["relations"] else ": none"))
    for r in p["relations"]:
        _only(r, ("a", "b", "difference", "members", "of", "runs", "forms", "from", "licence"), "relation")
        out.append(f"{r['a']} minus {r['b']} = {_mz(r['difference'])} | forms: {' or '.join('(%s, %s)' % tuple(x) for x in r['forms']) or 'none fits'} | {r['members']} of {r['of']} members, {r['runs']} runs | from {_from(r, every)}")
    out.append("LIMITS OF THE PROGRAMS: " + "; ".join(_flat(p["limits"])))
    return "\n".join(out) + "\n"


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("packs", nargs="+")
    q.add_argument("--out")
    a = q.parse_args(argv)
    for f in a.packs:
        t = files.read_text(f)
        x = lay(files.read_json(f))
        print("%s %d characters of JSON, %d of text (%.0f %%)" % (os.path.basename(f), len(t), len(x), 100 * len(x) / len(t)))
        if a.out:
            os.makedirs(a.out, exist_ok=True)
            files.write_text(x, os.path.join(a.out, os.path.splitext(os.path.basename(f))[0] + ".txt"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
