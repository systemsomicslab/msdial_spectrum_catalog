"""Builds the evidence packs of a list of families, in one or more forms.

  python tools/lipid_proposal/build.py --data DATA --members MEMBERS.tsv[.gz] --to OUT [--families FAMILIES.tsv] [--pairs PAIRS] [--energies TABLE.tsv ...]
         [--run-errors ERRORS.tsv] [--hidden HIDDEN.tsv] [--forbid WORDS.txt ...] [--forms local shareable shareable:nc_nd ...]

DATA      folder of tools/lipid_series: nodes.parquet, spec.parquet, runs2.parquet, context.json, runs/
MEMBERS   family_members.tsv.gz of tools/lipid_series/find.py, or a table with the same columns; all its families are built
FAMILIES  families.tsv of the same step: rank, false share, nearest class; only for the local form
PAIRS     pairs of tools/ms2_neighbours with the column adduct (n_edges_pos.parquet, n_edges_neg.parquet)
ERRORS    table of run_errors.py: measured error of the MS/MS masses of every run. Without it no pack says that its masses are reliable
HIDDEN    family, classes (separated by |): names that are left out of the neighbours, for a family of a known class that serves as a control
forms     local: everything. shareable: only spectra of studies that may be passed on, and values computed from them; add :nc_nd for studies under a non-commercial or
          no-derivatives licence, :rule_names for classes that the lipid rules gave, :run_shift for the mass shift of a run. Each addition is a decision of the author.

Out: OUT/<form>/<pack id>.json, OUT/index.tsv (one row per family and form, also for packs that cannot be made), OUT/studies.tsv (for the guard).
A shareable pack is written only when the guard has nothing against it. The same input gives the same files. No service is contacted."""
from __future__ import annotations

import argparse
import os
import sys
import time

import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import files, guard, inputs, pack  # noqa: E402
from lipid_proposal.licences import LOCAL, shareable  # noqa: E402

SWITCHES = {"nc_nd", "rule_names", "run_shift"}
COLUMNS = ["family", "form", "pack_id", "made", "why_not", "checksum", "series", "compositions", "carbon_numbers", "spectra", "studies", "constant", "whole", "one_chain", "chain_share", "chain_by_chance", "partner_differences",
           "retention_runs", "relations", "neighbour_classes", "neighbour_classes_that_support", "in_silico", "ms2_masses", "looks_like_m2", "blank", "members_with_a_blank", "spectra_with_energy", "bytes"]


def read_form(text):
    """'shareable:nc_nd' -> policy."""
    first, *more = text.split(":")
    if first == "local" and not more:
        return LOCAL
    if first != "shareable" or set(more) - SWITCHES:
        raise ValueError(f"unknown form {text}")
    return shareable(("open", "citation", "terms") + (("nc_nd",) if "nc_nd" in more else ()), "rule_names" in more, "run_shift" in more)


def folder_of(text):
    return text.replace(":", "-").replace("_", "-")


def counts(p):
    s = p["series"]
    best = max(s, key=lambda x: x["compositions"])
    return dict(series=len(s), compositions=sum(x["compositions"] for x in s), carbon_numbers=best["carbon_numbers"], spectra=p["family"]["spectra"], studies=p["family"]["studies"],
                constant=sum(len(x["constant"]) for x in s), whole=sum(len(x["whole"]) for x in s), one_chain=sum(len(x["one_chain"]) for x in s), chain_share=best["chain_ions"]["share_of_members"],
                chain_by_chance=best["chain_ions"]["by_chance"], partner_differences=sum(len(x["ion_form"]["partners"]) for x in s), retention_runs=sum(x["retention"]["runs"] for x in s), relations=len(p["relations"]),
                neighbour_classes=len(p.get("neighbours", [])), neighbour_classes_that_support=sum(x["supports"] != "grouping only" for x in p.get("neighbours", [])), in_silico=len(p.get("in_silico", [])),
                ms2_masses="; ".join(x["ms2_masses"]["status"] for x in s), looks_like_m2=sum(2 * m["two_below"]["looks_like_m2"] >= m["two_below"]["spectra"] for x in s for m in x["members"]),
                blank=p["blank"]["status"], members_with_a_blank=p["blank"]["members_tested"], spectra_with_energy=sum(x["spectra"] for x in p["occurrence"]["energies"] if x["name"] != "not known"))


def build_all(families, forms, to, studies, hidden=None, forbidden=frozenset(), log=print):
    """Writes the packs and returns the rows of index.tsv."""
    out, t0 = [], time.time()
    for form in forms:
        policy, folder = read_form(form), os.path.join(to, folder_of(form))
        os.makedirs(folder, exist_ok=True)
        for f in families.families:
            p, why = pack.build(families, f, policy, (hidden or {}).get(f, ()))
            row = dict(family=f, form=form, pack_id=pack.pack_id(families.rows[families.rows.family == f]), made="no", why_not=why or "")
            if p:
                bad = guard.check(p, studies, policy, forbidden) if policy.form == "shareable" else guard.schema_check.errors(p, guard.schema_check.load("pack.schema.json"))
                if bad:
                    row["why_not"] = "refused: " + "; ".join(bad[:3])
                else:
                    text = pack.dump(p)
                    files.write_text(text, os.path.join(folder, p["pack_id"] + ".json"))
                    row.update(made="yes", checksum=pack.checksum(text), bytes=len(text.encode()), **counts(p))
            out.append(row)
        log("[%4.0f s]" % (time.time() - t0), form, "made", sum(r["made"] == "yes" for r in out if r["form"] == form), "of", len(families.families))
    return out


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--data", required=True)
    q.add_argument("--members", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--families")
    q.add_argument("--pairs")
    q.add_argument("--energies", nargs="*", default=[])
    q.add_argument("--run-errors")
    q.add_argument("--hidden")
    q.add_argument("--forbid", nargs="*", default=[])
    q.add_argument("--forms", nargs="+", default=["local", "shareable", "shareable:nc_nd"])
    a = q.parse_args(argv)
    for f in a.forms:
        read_form(f)
    os.makedirs(a.to, exist_ok=True)
    members = pd.read_csv(a.members, sep="\t")
    table = pd.read_csv(a.families, sep="\t").set_index("family") if a.families else None
    data = inputs.load(a.data, members, table, a.energies, a.pairs, log=lambda *x: print(*x, flush=True), run_errors=pd.read_csv(a.run_errors, sep="\t") if a.run_errors else None)
    table = inputs.study_table(pd.read_parquet(os.path.join(a.data, "runs2.parquet")), files.read_json(os.path.join(a.data, "context.json")))
    files.write_tsv([dict(accession=k, repository=v["repository"], licence_text=v["licence_text"], words="|".join(sorted(v["words"]))) for k, v in sorted(table.items())],
                    ["accession", "repository", "licence_text", "words"], os.path.join(a.to, "studies.tsv"))
    hidden = {int(r["family"]): tuple(r["classes"].split("|")) for r in files.read_tsv(a.hidden)} if a.hidden else {}
    rows = build_all(data, a.forms, a.to, guard.read_studies(os.path.join(a.to, "studies.tsv")), hidden, guard.read_forbidden(a.forbid), log=lambda *x: print(*x, flush=True))
    files.write_tsv(rows, COLUMNS, os.path.join(a.to, "index.tsv"))
    refused = [r for r in rows if r["why_not"].startswith("refused")]
    for r in refused:
        print("not written: family", r["family"], r["form"], r["why_not"])
    return 2 if refused else 0


if __name__ == "__main__":
    sys.exit(main())
