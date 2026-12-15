"""Build the frozen L3-SI V1 rule file from the WS8 evaluation outputs (handback 44).

The output is local-only: its lists come from evaluations on private (VS20) and unpublished (ZTScan) data. This
script holds no list content itself; it selects, by the V1 decisions, from:

- Phase 2 rules (`phase2_rules.local-glacier.tsv`): the final (fold = all) RLpub_noCE lists at target 0.8 for
  hexose pos/neg and glycosyl_any neg (gate K_A) and phosphate neg and sulfo neg (gate K1). RLpub_noCE is used
  because campaign spectra carry no collision energy and because it holds no GLACIER-assisted item.
- K2 measured values (`k2_lists.tsv`, VS20, real MS-FINDER top-K gate): precision, its interval, recall.
- WS8-P3 lipid lists T02 and T13 at target 0.9, claim A (`tags/T0x/lists.local-ztscan.tsv`), with the p3 out-of-fold
  precision and recall (`pr_table.local-ztscan.tsv`) and the loss window of `prep/params.local-ztscan.json`;
  marked provisional (author, 2026-12-16).

Usage: python -I build_rules_v1.py <phase2 dir> <k2 eval dir> <lipid p3 run dir> <output json>
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

FORMULA_LISTS = [  # (tag, mode, adduct, gate, k2 gate row, name)
    ("hexose", "pos", "[M+H]+", "K_A", "K_A", "hexose (any hexosyl unit)"),
    ("hexose", "neg", "[M-H]-", "K_A", "K_A", "hexose (any hexosyl unit)"),
    ("glycosyl_any", "neg", "[M-H]-", "K_A", "K_A", "glycosyl (any sugar unit)"),
    ("phosphate", "neg", "[M-H]-", "K1", "K=1", "phosphate"),
    ("sulfo", "neg", "[M-H]-", "K1", "K=1", "sulfo (sulfate or sulfonate)"),
]
VARIANT, TARGET = "RLpub_noCE", "0.8"
LIPID_LISTS = [("T02", "phosphoethanolamine", "phosphoethanolamine head group"),
               ("T13", "trimethylammonium", "trimethylammonium (choline-type) head group")]
LIPID_TARGET = "0.9"
DECOY_SHIFTS = [-11, -9, -7, -5, -3, 3, 5, 7, 9, 11]
RULE = re.compile(r"\[(.+?) r>=([0-9.]+) (any|POS|NEG)\]")


def read_tsv(path: Path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def k_rule(path: Path) -> dict:
    edges = {"<200": 0, ">=1000": 1000}
    pairs = []
    for row in read_tsv(path):
        label = row["bin"]
        low = edges[label] if label in edges else int(label.split("-")[0])
        pairs.append((low, int(row["K_A"])))
    pairs.sort()
    return {"bins": [p[0] for p in pairs], "k": [p[1] for p in pairs]}


def main(phase2: Path, k2: Path, lipid: Path, output: Path) -> None:
    rules = read_tsv(phase2 / "phase2_rules.local-glacier.tsv")
    k2rows = read_tsv(k2 / "k2_lists.tsv")
    lists = []
    for tag, mode, adduct, gate, k2gate, name in FORMULA_LISTS:
        selected = sorted((r for r in rules if r["tag"] == tag and r["mode"] == mode and r["fold"] == "all"
                           and r["variant"] == VARIANT and r["target"] == TARGET),
                          key=lambda r: int(r["order"]))
        if not selected or any(r["ce"] != "all" or r["glacier_assisted"] != "False" for r in selected):
            raise SystemExit(f"{tag} {mode}: missing list or a CE-conditioned / GLACIER-assisted rule")
        measured = [r for r in k2rows if r["tag"] == tag and r["mode"] == mode and r["variant"] == VARIANT
                    and r["target"] == TARGET and r["gate"] == k2gate]
        if len(measured) != 1 or int(measured[0]["rules"]) != len(selected):
            raise SystemExit(f"{tag} {mode}: K2 row missing or rule count differs")
        m = measured[0]
        lists.append({
            "list_id": f"{tag}.{mode}.v1", "tag": tag, "name": name, "family": "formula", "mode": mode,
            "adducts": [adduct], "gate": gate,
            "rules": [{"items": [item.split(":", 1) for item in r["items"].split(" & ")], "r": float(r["r"])}
                      for r in selected],
            "measured": {"precision": float(m["precision"]), "precision_lo": float(m["prec_lo"]),
                         "precision_hi": float(m["prec_hi"]), "recall": float(m["recall"]),
                         "fired_groups": int(m["fired_groups"]), "true_groups": int(m["true_groups"]),
                         "source": f"K2 2026-12-12 (VS20, MS-FINDER top-K gate {k2gate}), {VARIANT} target {TARGET}"},
            "provisional": False})
    params = json.loads((lipid / "prep" / "params.local-ztscan.json").read_text(encoding="utf-8"))
    pr = read_tsv(lipid / "pr_table.local-ztscan.tsv")
    for code, tag, name in LIPID_LISTS:
        rows = [r for r in read_tsv(lipid / "tags" / code / "lists.local-ztscan.tsv")
                if r["population"] == "claimA" and r["target"] == LIPID_TARGET]
        if len(rows) != 1:
            raise SystemExit(f"{code}: claim-A {LIPID_TARGET} list not found")
        parsed = []
        for items, r, polarity in RULE.findall(rows[0]["list"]):
            parsed.append({"items": [[part.split(":")[0], float(part.split(":")[1])] for part in items.split(" & ")],
                           "r": float(r), "polarity": polarity})
        if len(parsed) != rows[0]["list"].count("["):
            raise SystemExit(f"{code}: could not parse every rule")
        m = [r for r in pr if r["tag"] == code and r["population"] == "claimA" and r["target"] == LIPID_TARGET]
        if len(m) != 1 or m[0]["passes"] != "True":
            raise SystemExit(f"{code}: pr_table row missing or not passing")
        lists.append({
            "list_id": f"{code}.v1", "tag": tag, "name": name, "family": "mass", "mode": None, "adducts": [],
            "gate": "none", "rules": parsed,
            "windows": {"ion_da": 0.010, "loss_da": 0.010, "loss_ppm": params["k_ppm"]},
            "measured": {"precision": float(m[0]["precision_median"]), "recall": float(m[0]["recall_median"]),
                         "fired_clusters": float(m[0]["fired_clusters_median"]),
                         "source": "WS8-P3 lipid p3 2026-12-15 (ZTScan DIA, claim A, out-of-fold median of 5x5 CV)"},
            "provisional": True})
    data = {
        "rules_version": "l3si-rules-v1",
        "description": "L3-SI V1 frozen lists (WS8 handback 44); local only",
        "formula_tolerance": json.loads((phase2 / "phase2_tolerance.json").read_text(encoding="utf-8")),
        "k_rule": k_rule(k2 / "k2_k_rule.tsv"),
        "precursor_exclusion_da": 0.020,
        "decoy_shifts": DECOY_SHIFTS,
        "emission": {"min_precision": 0.9, "max_fdr": 0.10, "min_fired": 20},
        "lists": lists,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(data, indent=1), encoding="utf-8")
    print(json.dumps({"lists": [(x["list_id"], len(x["rules"]), x["measured"]["precision"]) for x in lists]}))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    main(*(Path(a) for a in sys.argv[1:]))
