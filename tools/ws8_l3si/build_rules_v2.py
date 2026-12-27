"""Collect the frozen L3-SI lists and their single ions into one V2 rule file. Nothing is tuned here.

usage: python tools/ws8_l3si/build_rules_v2.py --v1 <V1 rule file> --mined <phase 2 rules TSV> --lipid <folder of the lipid lists>
           --lipid-names <JSON: list name to motif> --class-rules <class_rules.tsv of LBM2>
           [--new-lists <JSON of select_lists.py>] --out <rule file>

Motif layer: the V1 lists as they are; the mined lists that V1 left out; for a motif without a mined list its
pre-registered rule (any literature ion of "f0"); the lipid lists; the lists that select_lists.py chose among
literature ions on a public library, one per precursor type (`.v3`). Signal layer: every ion or loss of the P2
diagnostics, of motif-definitions.json and of the rules above, each as a tag of its own. The output holds private
lists: it stays on the machine and is named by its checksum.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from msdial_spectrum_catalog.l3si.formula import ELECTRON, ELEMENTS, mass, parse_formula  # noqa: E402
from msdial_spectrum_catalog.l3si.rules import load_rules  # noqa: E402

VARIANT, TARGET = "RLpub_noCE", "0.8"      # the choice V1 was frozen with
FLAT = {"ion_da": 0.01, "loss_da": 0.01, "loss_ppm": 0.0}   # P2 diagnostics: 0.01 Da
SAME_DA = 0.003                            # a mined mass this close to a known ion or loss is that ion or loss
POLARITY = {"pos": "POS", "neg": "NEG"}
ADDUCT = {"pos": ["[M+H]+"], "neg": ["[M-H]-"]}


def rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t"))


def hill(text: str) -> str:
    """One spelling per formula: C, H, then the other elements by name."""
    counts = {e: n for e, n in zip(ELEMENTS, parse_formula(text)) if n}
    order = [e for e in ("C", "H") if e in counts] + sorted(e for e in counts if e not in ("C", "H"))
    if "C" not in counts:
        order = sorted(counts)
    return "".join(e + (str(counts[e]) if counts[e] > 1 else "") for e in order)


def item_mass(kind: str, formula: str, mode: str) -> float:
    value = mass(parse_formula(formula))
    return value if kind == "nl" else value + (ELECTRON if mode == "neg" else -ELECTRON)


def parse_lipid_list(text: str) -> list[dict]:
    rules = []
    for part in re.findall(r"\[([^\]]+)\]", text):
        body, tail = part.split(" r>=")
        r, polarity = tail.split()
        items = [[kind, float(value)] for kind, value in (item.split(":") for item in body.split(" & "))]
        rules.append({"items": items, "r": float(r), "polarity": polarity})
    return rules


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--v1", "--mined", "--lipid", "--lipid-names", "--class-rules", "--out"):
        parser.add_argument(name, required=True, type=Path)
    parser.add_argument("--new-lists", type=Path)
    parser.add_argument("--withheld", type=Path, help="JSON list for grade.withheld, such as withheld-names.json")
    parser.add_argument("--lipid-table", default="lists.tsv", help="name of the list table in each folder of --lipid")
    args = parser.parse_args()
    definitions = json.loads((HERE / "motif-definitions.json").read_text(encoding="utf-8"))
    motifs = definitions["motifs"]
    v1 = json.loads(args.v1.read_text(encoding="utf-8"))
    lists = []
    for item in v1["lists"]:
        lists.append({**item, "layer": "motif", "motifs": [item["tag"]],
                      "info": {"source": "V1 list, unchanged", "since": "v1"}})
    have = {(item["tag"], item["mode"]) for item in lists}

    mined: dict = {}
    for row in rows(args.mined):
        if row["fold"] == "all" and row["variant"] == VARIANT and row["target"] == TARGET:
            mined.setdefault((row["tag"], row["mode"]), []).append(row)
    for (tag, mode), found in sorted(mined.items()):
        if (tag, mode) in have:
            continue
        found.sort(key=lambda row: int(row["order"]))
        lists.append({
            "list_id": f"{tag}.{mode}.v2", "tag": tag, "name": motifs[tag]["name"], "family": "formula", "mode": mode,
            "adducts": ADDUCT[mode], "gate": "K_A" if tag in definitions["k_gate"]["K_A"] else "K1",
            "rules": [{"items": [part.split(":") for part in row["items"].split(" & ")], "r": float(row["r"])}
                      for row in found],
            "layer": "motif", "motifs": [tag], "info": {"source": "mined list of phase 2, not in V1", "since": "v2"}})
        have.add((tag, mode))
    for tag, motif in motifs.items():
        for mode, items in motif.get("f0", {}).items():
            if (tag, mode) in have:
                continue
            lists.append({
                "list_id": f"{tag}.{mode}.v2", "tag": tag, "name": motif["name"], "family": "formula", "mode": mode,
                "adducts": motif.get("f0_adducts", {}).get(mode, ADDUCT[mode]),
                "gate": "K_A" if tag in definitions["k_gate"]["K_A"] else "K1",
                "rules": [{"items": [item.split(":")], "r": 0.01} for item in items],
                "layer": "motif", "motifs": [tag],
                "info": {"source": "literature ion rule (no mined list passed)", "since": "v2"}})
            have.add((tag, mode))

    left_out = []
    windows = next(item["windows"] for item in v1["lists"] if item["family"] == "mass")
    for name, tag in json.loads(args.lipid_names.read_text(encoding="utf-8")).items():
        if any(item["list_id"] == f"{name}.v1" for item in lists):
            continue
        path = args.lipid / name / args.lipid_table
        table = {(row["population"], float(row["target"])): row["list"] for row in rows(path)} if path.exists() else {}
        chosen = next((key for key in (("claimA", 0.9), ("claimA", 0.8), ("claimB", 0.9), ("claimB", 0.8))
                       if table.get(key)), None)
        if chosen is None:
            left_out.append({"tag": name, "name": tag, "reason": "no rule: no list was learned"})
            continue
        lists.append({
            "list_id": f"{name}.v2", "tag": tag, "name": motifs[tag]["name"], "family": "mass", "mode": None,
            "rules": parse_lipid_list(table[chosen]), "windows": windows, "provisional": True, "layer": "motif",
            "motifs": [tag], "info": {"source": f"lipid list ({chosen[0]}, target {chosen[1]:g})", "since": "v2"}})

    signal_lists = list(lists)     # the single ions of the new lists stay in the lists
    for item in json.loads(args.new_lists.read_text(encoding="utf-8")) if args.new_lists else ():
        tag = item["motif"]
        known = item["precursor_types"] in ([ADDUCT["pos"][0]], [ADDUCT["neg"][0]])
        lists.append({
            "list_id": f"{tag}.{item['group']}.{item['version']}", "tag": tag, "name": motifs[tag]["name"],
            "family": "formula", "mode": item["mode"], "adducts": item["precursor_types"],
            "gate": "K_A" if known and tag in definitions["k_gate"]["K_A"] else "K1", "rules": item["rules"],
            "layer": "motif", "motifs": [tag],
            "info": {"source": "literature ions, chosen on VS20 for each precursor type", "since": item["version"]}})

    for tag, motif in motifs.items():
        for mode, items in motif.get("m0", {}).items():
            lists.append({
                "list_id": f"{tag}.{mode}.m0", "tag": tag, "name": motif["name"], "family": "mass", "mode": mode,
                "rules": [{"items": [["nl" if kind == "nl" else "ion", round(item_mass(kind, formula, mode), 6)]],
                           "r": 0.01, "polarity": POLARITY[mode]} for kind, formula in (x.split(":") for x in items)],
                "windows": FLAT, "adducts": ADDUCT[mode], "layer": "motif", "motifs": [tag],
                "info": {"source": "literature ions, no formula needed", "since": "v3"}})

    # signal layer
    signals: dict = {}

    def add(kind, mode, motif, source, formula=None, value=None, adducts=None, frozen=False):
        if formula is not None:
            formula = hill(formula)
            value = item_mass(kind, formula, mode)
            key = (kind, formula, mode)
        else:
            near = [(abs(s["value"] - value), k) for k, s in signals.items()
                    if (k[0] == "nl") == (kind == "nl") and k[2] == mode and abs(s["value"] - value) <= SAME_DA]
            key = min(near)[1] if near else (kind, f"{value:.4f}", mode)
        s = signals.setdefault(key, {"value": value, "formula": formula, "motifs": [], "sources": [],
                                     "adducts": set(), "any_adduct": False, "frozen": False})
        if motif not in s["motifs"]:
            s["motifs"].append(motif)
        if source not in s["sources"]:
            s["sources"].append(source)
        s["frozen"] |= frozen
        if adducts is None:
            s["any_adduct"] = True
        else:
            s["adducts"] |= set(adducts)

    for row in rows(HERE.parent / "ws8_p2" / "diagnostics-p2.tsv"):
        add({"product_ion": "pi", "neutral_loss": "nl"}[row["kind"]], row["ion_mode"],
            definitions["diagnostic_motifs"][row["motif_id"]], "P2 diagnostic", row["formula"],
            adducts=row["precursor_types"].split(";"), frozen=True)
    for part, source in (("block", "literature"), ("support", "literature, supporting")):
        for tag, motif in motifs.items():
            for mode, items in motif.get(part, {}).items():
                for item in items:
                    kind, formula = item.split(":")
                    adducts = ADDUCT[mode] + (["[M]+"] if tag in ("trimethylammonium", "carnitine_backbone",
                                                                  "phosphocholine") else [])
                    add(kind, mode, tag, source, formula, adducts=adducts)
    for item in signal_lists:
        for rule in item["rules"]:
            for kind, value in rule["items"]:
                if item["family"] == "formula":
                    add(kind, item["mode"], item["tag"], f"list {item['list_id']}", value, adducts=item["adducts"])
                else:
                    modes = ("pos", "neg") if rule["polarity"] == "any" else (rule["polarity"].lower(),)
                    for mode in modes:
                        add("nl" if kind == "nl" else "ion", mode, item["tag"], f"list {item['list_id']}",
                            value=float(value))
    known = []   # names for mined masses, from the fragments that LBM2's class rules use
    for row in rows(args.class_rules):
        if row["item_kind"] in ("ion", "nl") and row["formula"] and re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", row["formula"]):
            known.append((row["item_kind"], float(row["exact_mass"]), row["formula"]))
    block = {(kind, hill(formula), mode, tag) for tag, motif in motifs.items()
             for mode, items in motif.get("block", {}).items() for kind, formula in (item.split(":") for item in items)}
    for (kind, label, mode), s in signals.items():
        maybe = sorted({formula for k, m, formula in known if (k == "nl") == (kind == "nl")
                        and abs(m - s["value"]) <= SAME_DA}) if s["formula"] is None else []
        unlimited = s["any_adduct"] and not s["frozen"]
        lists.append({
            "list_id": f"{kind}.{label}.{mode}", "tag": s["motifs"][0], "family": "mass", "mode": mode,
            "name": ("neutral loss " if kind == "nl" else "product ion ") + (s["formula"] or f"{s['value']:.4f}"),
            "rules": [{"items": [["nl" if kind == "nl" else "ion", round(s["value"], 6)]], "r": 0.01,
                       "polarity": POLARITY[mode]}],
            "windows": FLAT if s["formula"] else windows, "adducts": [] if unlimited else sorted(s["adducts"]),
            "layer": "signal", "motifs": s["motifs"],
            "info": {"formula": s["formula"] or "", "possible_formula": ";".join(maybe), "since": "v2",
                     "source": "; ".join(s["sources"]),
                     "block": [tag for tag in s["motifs"] if (kind, label, mode, tag) in block]}})
    for tag, motif in motifs.items():
        for mode in ("pos", "neg"):
            if not any(item["layer"] == "motif" and item["tag"] == tag
                       and (item["mode"] == mode or item["family"] == "mass"
                            and any(rule["polarity"] in ("any", POLARITY[mode]) for rule in item["rules"]))
                       for item in lists):
                left_out.append({"tag": f"{tag}.{mode}", "name": motif["name"], "reason": "no rule in this ion mode"})
    payload = {key: value for key, value in v1.items() if key not in ("lists", "emission")}
    payload.update(rules_version="l3si-rules-v2", emission=v1["emission"], lists=lists, left_out=left_out,
                   motifs={tag: {"name": motif["name"], "short": motif["short"],
                                 "smarts": [text for part in motif["smarts"] for text in
                                            (definitions["fragments"][part[1:]] if part[0] == "@" else [part])]}
                           for tag, motif in motifs.items()},
                   description="L3-SI V2: every frozen motif list and every single ion or loss; local only",
                   grade={"min_right": 0.9, "min_known": 30, "min_compounds": 10, "min_splits": 0.5,
                          "by_compound": True,
                          **({"withheld": json.loads(args.withheld.read_text(encoding="utf-8"))}
                             if args.withheld else {})})
    args.out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    checked = load_rules(args.out)
    motif_lists = [item for item in checked.lists if item.layer == "motif"]
    print(len(motif_lists), "motif lists,", len(checked.lists) - len(motif_lists), "signals,", len(left_out),
          "left out; sha256", hashlib.sha256(args.out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
