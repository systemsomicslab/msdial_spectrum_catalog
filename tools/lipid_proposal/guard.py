"""Refuses a pack for sharing that holds anything else than public spectra and values computed from them.

  python tools/lipid_proposal/guard.py --studies studies.tsv [--forbid words.txt ...] [--allow-nc-nd] [--allow-rule-names] [--allow-run-shift] PACK.json ...

The guard does not trust the pack. It asks:
1. Is every key part of the format, and is no key there that only a local pack may hold (x-share in pack.schema.json)?
2. Does the policy written in the pack allow no more than the author allowed on the command line?
3. Is every source a study whose licence class, worked out here again from the table of studies, is allowed? (Lipid rules only when names given by rules are allowed.)
4. Does every item name its sources, and is its licence the strictest of them?
5. Is every free word (organism, sample type, instrument ...) a word that the public metadata of these studies hold? Are all other texts in the fixed form of their key (schema), or one of the texts that the programs write?
6. Is there no word of the private lists (words of the format itself left aside), no InChIKey, no path, no run key, no name of a library file in any text?
7. Is the file exactly what pack.py writes for its content? (A key that is there twice would hide its first value from this program, not from a reader of the file.)

What it cannot see: where a number came from. A pack must therefore be made by build.py, which computes a shareable pack from the allowed spectra only.
studies.tsv: accession, repository, licence_text, words (separated by |). Exit code 0: every pack may be shared; 2: at least one is refused."""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import chem, files, limits, schema_check  # noqa: E402
from lipid_proposal.licences import licence_class, shareable, strictest  # noqa: E402

LOOKS_PRIVATE = [("a path", re.compile(r"[A-Za-z]:[\\/]|\\\\|(?:^|\s)/[\w.-]+/")), ("an InChIKey", re.compile(r"\b[A-Z]{14}(?:-[A-Z]{10}-[A-Z])?\b")), ("an InChI", re.compile(r"InChI=")),
                 ("a run key", re.compile(r"\b[0-9a-f]{20,}\b")), ("a library file", re.compile(r"\.(?:msp|lbm2?|dbs|mgf|sqlite)\b", re.I))]
RULES = "lipid rules of MS-DIAL; the list of molecules comes from a private library"          # the only text of a source that is no study
GROUPS = {"TFA", "IsoProp", "DMSO"}                                                          # names of solvents in the ion forms of MS-DIAL, beside chemical formulas and those of chem.py
CLASS_NAME = re.compile(r"(?:(?:[A-Z0-9][a-z]{0,2}-?){2,10}|LPE-N \(FA|LPS-N \(FA)")              # AHexCer, Ac3PIM2; the last two are cut off by MS-DIAL itself
METADATA = {"organisms", "sample_types", "chromatography", "makers", "instruments"}
ENERGY = re.compile(r"^(?:not known|\d+(?:\.\d+)?(?:[,/ -]+\d+(?:\.\d+)?)*(?: (?:eV|NCE|NCE mean of steps|V|%))?(?: \((?:lower end of a ramp|several energies in one precursor window|not recorded)\))?)$")


def read_studies(path):
    return {r["accession"]: dict(repository=r["repository"], licence_text=r["licence_text"], words={w for w in r["words"].split("|") if w}) for r in files.read_tsv(path)}


def texts(x, at="$"):
    """(place, text) of every string, the keys of dictionaries included."""
    if isinstance(x, str):
        yield at, x
    elif isinstance(x, dict):
        for k, v in x.items():
            yield at + ".(key)", str(k)
            yield from texts(v, f"{at}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from texts(v, f"{at}[{i}]")


def _marked(value, schema, root, rule_names, at="$"):
    """Keys that the schema marks as local only."""
    schema = schema_check.resolve(schema, root)
    out = []
    for s in [schema, *schema.get("anyOf", [])]:
        s = schema_check.resolve(s, root)
        if isinstance(value, dict):
            for k, v in value.items():
                p = s.get("properties", {}).get(k)
                if p is None:
                    continue
                mark = p.get("x-share", "yes")
                if mark == "never" or (mark == "rule_names" and not rule_names):
                    out.append(f"{at}.{k}: only for a local pack" + (" (names given by lipid rules are not allowed)" if mark == "rule_names" else ""))
                elif mark not in ("yes", "never", "rule_names"):
                    out.append(f"{at}.{k}: the schema has an unknown mark")
                else:
                    out += _marked(v, p, root, rule_names, f"{at}.{k}")
        elif isinstance(value, list) and "items" in s:
            for i, v in enumerate(value):
                out += _marked(v, s["items"], root, rule_names, f"{at}[{i}]")
    return out


def own_words(schema):
    """Key names and fixed values of the format itself, in lower case. A compound of a private library may be called "name"; that makes the key no secret."""
    out = set()
    if isinstance(schema, dict):
        out |= {str(k).lower() for k in schema.get("properties", {})} | {str(v).lower() for v in [*schema.get("enum", []), schema.get("const", "")]}
        for v in schema.values():
            out |= own_words(v)
    elif isinstance(schema, list):
        for v in schema:
            out |= own_words(v)
    return out


def ion_form(text):
    """Is it an ion form of short groups that have a mass, and not a text in brackets?"""
    m = re.fullmatch(r"\[\d{0,2}M((?:[+-]\d{0,2}[A-Za-z][A-Za-z0-9]{0,9}){0,4})\]\d?[+-]", text) if isinstance(text, str) else None
    return bool(m) and all(x in GROUPS or chem.mass(chem._SPECIAL.get(x, x)) is not None for x in re.findall(r"[+-]\d*([A-Za-z][A-Za-z0-9]*)", m[1]))


def _class_names():
    return {r["name"] for r in files.read_tsv(os.path.join(schema_check.HERE, "classes.tsv"))}


def class_name(text, table):
    """A class name of the public table, or a text of that form (capitals and digits, then the marks O-, P-, ;O2)."""
    return text in table or CLASS_NAME.fullmatch(re.sub(r"(?: [OP]-)?(?: ;O\d?)?$", "", text)) is not None


def _items(x, at="$"):
    if isinstance(x, dict):
        if "from" in x:
            yield at, x
        for k, v in x.items():
            yield from _items(v, f"{at}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _items(v, f"{at}[{i}]")


def check(pack, studies, policy, forbidden=frozenset(), schema=None):
    """List of reasons why the pack may not be shared; empty when it may. policy: licences.shareable(...) as the author allowed it. forbidden: lower-case words."""
    schema = schema or schema_check.load("pack.schema.json")
    out = schema_check.errors(pack, schema)
    if not isinstance(pack, dict) or not isinstance(pack.get("sources"), list):
        return out or ["$: is no pack"]
    if pack.get("form") != "shareable":
        out.append("$.form: is not a pack for sharing")
    p = pack.get("policy") if isinstance(pack.get("policy"), dict) else {}
    extra = set(p.get("licences") or []) - set(policy.licences)
    if extra:
        out.append("$.policy: licence classes that were not allowed: " + ", ".join(sorted(map(str, extra))))
    for k in ("rule_names", "run_shift"):
        if p.get(k) is not False and not getattr(policy, k):
            out.append(f"$.policy.{k}: was not allowed")
    out += _marked(pack, schema, schema, policy.rule_names)
    # sources: the licence is worked out again from the table of studies
    licence, words = {}, set()
    for i, s in enumerate(pack["sources"]):
        at = f"$.sources[{i}]"
        if not isinstance(s, dict) or not isinstance(s.get("id"), str):
            out.append(at + ": cannot be read")
            continue
        if s["id"] in licence:
            out.append(f"{at}: the id {s['id']} is there twice")
        kind = s.get("kind")
        if s.get("name", RULES) != RULES or ("name" in s) != (kind == "lipid_rules"):
            out.append(at + ".name: a free text; only the lipid rules have a name, and it is fixed")
        if kind == "lipid_rules" and {"accession", "repository", "licence_text"} & set(s):
            out.append(at + ": the lipid rules are no study")
        if kind in ("study", "public_database"):          # a public database needs a row in the table as well
            known = studies.get(s.get("accession"))
            c = "unknown" if known is None else licence_class(known["repository"], known["licence_text"])
            if known is None:
                out.append(at + ": the study is not in the table of studies")
            else:
                words |= known["words"]
                if (s.get("repository"), s.get("licence_text")) != (known["repository"], known["licence_text"]):
                    out.append(at + ": repository or licence text differ from the table of studies")
            if c != s.get("licence"):
                out.append(f"{at}: the licence class is {c}, not {s.get('licence')}")
            if c not in policy.licences:
                out.append(f"{at}: studies of the class {c} are not allowed")
        elif kind == "lipid_rules" and policy.rule_names:
            c = "private"
        else:
            c = "private"
            out.append(f"{at}: a source of the kind {kind} may not be shared")
        licence[s["id"]] = c
    n = 0
    for at, x in _items(pack):
        n += 1
        ids = x["from"] if isinstance(x["from"], list) else []
        gone = [i for i in ids if i not in licence]
        if gone or not ids:
            out.append(f"{at}: names no source, or one that is not in the list")
        elif x.get("licence") != strictest(licence[i] for i in ids):
            out.append(f"{at}: the licence is not the strictest of its sources")
    if not n:
        out.append("$: no item names a source")
    # words
    o = pack.get("occurrence") if isinstance(pack.get("occurrence"), dict) else {}
    for k in METADATA:
        for x in o.get(k) or []:
            if isinstance(x, dict) and x.get("name") not in words:
                out.append(f"$.occurrence.{k}: a word that the metadata of the studies do not hold")
    for x in o.get("energies") or []:
        if isinstance(x, dict) and not ENERGY.match(str(x.get("name"))):
            out.append("$.occurrence.energies: is no collision energy")
    # texts that the schema cannot fix
    if pack.get("limits") != json.loads(json.dumps(limits.written())):
        out.append("$.limits: are not the limits of these programs")
    own, table = own_words(schema), _class_names()
    for at, t in texts(pack):
        if (at.endswith(".form") and at != "$.form" or ".this_and_partner[" in at or ".forms[" in at) and not ion_form(t):
            out.append(f"{at}: is no ion form")
        for what, r in LOOKS_PRIVATE:
            if r.search(t):
                out.append(f"{at}: looks like {what}")
        class_of_rules = policy.rule_names and at.endswith(".compound_class")
        if class_of_rules and not class_name(t, table):
            out.append(f"{at}: the name of a species, not of a class" if t.lower().startswith("named") else f"{at}: has not the form of a class name")
        if t.strip().lower() in forbidden and t.strip().lower() not in own and not (class_of_rules and t in table):
            out.append(f"{at}: a word of the private lists")
    return list(dict.fromkeys(out))


def read_forbidden(paths):
    return frozenset(w.strip().lower() for p in paths or [] for w in files.read_text(p).split("\n") if len(w.strip()) >= 3)


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("packs", nargs="+")
    q.add_argument("--studies", required=True)
    q.add_argument("--forbid", nargs="*", default=[], help="text files with one private word per line, for example the names of a private library")
    q.add_argument("--allow-nc-nd", action="store_true")
    q.add_argument("--allow-rule-names", action="store_true")
    q.add_argument("--allow-run-shift", action="store_true")
    a = q.parse_args(argv)
    studies, forbidden = read_studies(a.studies), read_forbidden(a.forbid)
    policy = shareable(("open", "citation", "terms") + (("nc_nd",) if a.allow_nc_nd else ()), a.allow_rule_names, a.allow_run_shift)
    refused = 0
    for f in a.packs:
        try:
            t = files.read_text(f)
            p = json.loads(t)
            bad = check(p, studies, policy, forbidden)
            if t != files.json_text(p):
                bad.append("$: the file is not written as pack.py writes it; something may be hidden, for example under a key that is there twice")
        except ValueError as e:
            bad = [f"cannot be read: {e}"]
        refused += bool(bad)
        print(os.path.basename(f), "may be shared" if not bad else "REFUSED")
        for x in bad[:20]:
            print("   ", x)
        if len(bad) > 20:
            print("    and", len(bad) - 20, "more")
    return 2 if refused else 0


if __name__ == "__main__":
    sys.exit(main())
