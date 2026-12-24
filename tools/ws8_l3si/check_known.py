"""Check the fired tags of an L3-SI run on spectra whose structure is known.

    python tools/ws8_l3si/check_known.py --run <run dir> --units <unit list JSON> --out <folder>

A spectrum counts as known when its representative candidate is a strict reference match or a rule-based LBM2 lipid.
The structure is that candidate, a library match and not a standard measured in the study. Whether it carries the
substructure is read from its SMILES; a lipid without a SMILES is judged by its class, for the two head-group tags
only. Everything else is left out and counted.

The output holds counts only, no name or structure, and stays local. The verdict covers every known spectrum where
the list fired; a list is judged when it has at least --min-cases of them. The same share is also given for strict
matches (mostly small molecules) and LBM2 lipids apart, because the formula lists were calibrated on small molecules,
and for the emitted tags. Needs RDKit.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from msdial_spectrum_catalog.devset import refuse_analysis_output  # noqa: E402
from msdial_spectrum_catalog.l3si.sources import LIBRARY_GATE_TIERS  # noqa: E402
from msdial_spectrum_catalog.msemblator_batch import load_units  # noqa: E402
from msdial_spectrum_catalog.msemblator_export import representative_tiers  # noqa: E402

# The definitions the lists were evaluated with (WS8, truth audit of 2026-12-01).
_ANOMERIC = "[#6;R;H1;!$([#6][CH2][#8])]"
_HEXOSE = ["[#6;R;H1]1[#8;R][#6;R]([CH2][#8])[#6;R]([#8])[#6;R]([#8])[#6;R]1[#8]",
           "[#6;R;H0]1([#8])([CH2][#8])[#8;R][#6;R]([CH2][#8])[#6;R]([#8])[#6;R]1[#8]",
           "[#6;R;H0]1([#8])([CH2][#8])[#8;R][CH2;R][#6;R]([#8])[#6;R]([#8])[#6;R]1[#8]",
           "[#6;R;H1]1[#8;R][#6;R]([#6;!R]([#8])[CH2][#8])[#6;R]([#8])[#6;R]1[#8]",
           "[CH1;!R](=O)[CH1;!R]([#8])[CH1;!R]([#8])[CH1;!R]([#8])[CH1;!R]([#8])[CH2;!R][#8]",
           "[CH2;!R]([#8])[C;!R](=O)[CH1;!R]([#8])[CH1;!R]([#8])[CH1;!R]([#8])[CH2;!R][#8]"]
_OTHER_SUGARS = ["[#6;R;H1]1[#8;R][#6;R]([CH3])[#6;R]([#8])[#6;R]([#8])[#6;R]1[#8]",
                 "[#6;R;H1]1[#8;R][#6;R]([CH2][#8])[#6;R]([#8])[#6;R]([#8])[CH2;R]1",
                 f"{_ANOMERIC}1[#8;R][CH2;R][#6;R]([#8])[#6;R]([#8])[#6;R]1[#8]",
                 f"{_ANOMERIC}1[#8;R][#6;R;H1]([CH2][#8])[#6;R]([#8])[#6;R]1[#8]",
                 f"{_ANOMERIC}1[#8;R][CH2;R][#6;R]([#8])([CH2][#8])[#6;R]1[#8]",
                 "[#6;R;H1]1[#8;R][#6;R]([#6](=O)[#8])[#6;R]([#8])[#6;R]([#8])[#6;R]1[#8]"]
SMARTS = {
    "hexose": _HEXOSE,
    "glycosyl_any": _HEXOSE + _OTHER_SUGARS,
    "phosphate": ["[PX4](=O)(-[#8])(-[#8])-[#7,#8]"],
    "sulfo": ["[SX4](=[OX1])(=[OX1])(-[OX2,OX1-])-[#6,#7,#8,#16]"],
    "phosphoethanolamine": ["[#8]-P(=O)(-[#8])-O-[CH2]-[CH2]-[N;H2,H3+;!$(N[#6]=O)]"],
    "trimethylammonium": ["[NX4+]([CH3])([CH3])([CH3])-[#6]"],
}
_PE = {"PE", "LPE", "EtherPE", "EtherLPE", "OxPE", "EtherOxPE", "PE_Cer"}
_PC = {"PC", "LPC", "EtherPC", "EtherLPC", "OxPC", "EtherOxPC", "SM", "ASM", "CAR", "DGTS", "LDGTS", "DGCC", "LDGCC"}
PARTS = [(part, what) for part in ("strict", "lipid", "emitted") for what in ("known", "right")]
LIPID_CLASSES = {"phosphoethanolamine": _PE, "trimethylammonium": _PC}


class Truth:
    def __init__(self):
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        self._chem = Chem
        self._queries = {tag: [Chem.MolFromSmarts(text) for text in texts] for tag, texts in SMARTS.items()}
        self._cache = {}

    def __call__(self, tag: str, tier: str, candidate: dict) -> bool | None:
        """Whether the candidate carries the substructure; None when that cannot be read."""
        if tag not in SMARTS:
            raise ValueError(f"no structure definition for the tag {tag!r}")
        smiles = (candidate.get("smiles") or "").strip()
        if smiles not in self._cache:
            self._cache[smiles] = self._chem.MolFromSmiles(smiles) if smiles else None
        molecule = self._cache[smiles]
        if molecule is not None:
            return any(molecule.HasSubstructMatch(query) for query in self._queries[tag])
        ontology = (candidate.get("ontology") or "").strip()
        if tier == "LBM2" and tag in LIPID_CLASSES and ontology:
            return ontology in LIPID_CLASSES[tag]
        return None


def check(run: Path, units: list, accession: dict) -> dict:
    truth = Truth()
    cells = defaultdict(lambda: {"runs": set(), "studies": set(), "spectra": set(), "emitted": set(), "known": 0,
                                 "right": 0, "unreadable": 0, "compounds": defaultdict(list), "by": Counter(), "part": Counter(),
                                 "wrong_ontology": Counter()})
    states = Counter()
    for unit in units:
        key = unit["unit_key"]
        record = run / "units" / key / "unit.json"
        if not record.exists():
            states["not_tagged"] += 1
            continue
        summary = json.loads(record.read_text(encoding="utf-8"))
        states[summary["status"]] += 1
        if summary["status"] != "ok":
            continue
        with (run / "units" / key / "tags.tsv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        known = {}
        if any(row["tier"] in LIBRARY_GATE_TIERS for row in rows):
            known = representative_tiers(Path(unit["output_dir"]), summary["alignment_stem"])
        for row in rows:
            cell = cells[row["list_id"], row["tag"], row["provisional"]]
            spectrum = (key, row["alignment_id"])
            cell["runs"].add(key)
            cell["studies"].add(accession.get(key, key))
            cell["spectra"].add(spectrum)
            if row["emitted"] == "1":
                cell["emitted"].add(spectrum)
            if row["tier"] not in LIBRARY_GATE_TIERS:
                continue
            _, candidate = known[int(row["alignment_id"])]
            right = truth(row["tag"], row["tier"], candidate)
            if right is None:
                cell["unreadable"] += 1
                continue
            cell["known"] += 1
            cell["right"] += right
            parts = ["strict" if row["tier"] != "LBM2" else "lipid"] + ["emitted"] * (row["emitted"] == "1")
            for part in parts:
                cell["part"][part, "known"] += 1
                cell["part"][part, "right"] += right
            cell["by"][row["tier"], row["acquisition"], summary["instrument_class"], right] += 1
            block = (candidate.get("inchikey") or "")[:14] or candidate.get("name", "")
            cell["compounds"][block].append(right)
            if not right:
                cell["wrong_ontology"][(candidate.get("ontology") or "").strip() or "(none)"] += 1
    return {"states": dict(states), "cells": cells}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--units", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--min-cases", type=int, default=20)
    parser.add_argument("--min-right", type=float, default=0.90)
    args = parser.parse_args(argv)
    refuse_analysis_output(args.out)
    units, _ = load_units(args.units, [])
    result = check(args.run, units, {unit["unit_key"]: unit.get("accession") or unit["unit_key"] for unit in units})
    table = []
    for (list_id, tag, provisional), cell in sorted(result["cells"].items()):
        compounds = [sum(values) / len(values) for values in cell["compounds"].values()]
        share = cell["right"] / cell["known"] if cell["known"] else None
        verdict = "too_few_cases" if cell["known"] < args.min_cases else \
            "pass" if share >= args.min_right else "below"
        table.append({"list_id": list_id, "tag": tag, "provisional": provisional, "runs": len(cell["runs"]),
                      "studies": len(cell["studies"]), "spectra": len(cell["spectra"]),
                      "spectra_emitted": len(cell["emitted"]), "known": cell["known"], "right": cell["right"],
                      "share_right": "" if share is None else round(share, 4), "known_compounds": len(compounds),
                      "share_right_by_compound": round(sum(compounds) / len(compounds), 4) if compounds else "",
                      "structure_unreadable": cell["unreadable"], "verdict": verdict,
                      **{f"{part}_{what}": cell["part"][part, what] for part, what in PARTS}})
    args.out.mkdir(parents=True, exist_ok=True)
    fields = ["list_id", "tag", "provisional", "runs", "studies", "spectra", "spectra_emitted", "known", "right",
              "share_right", "known_compounds", "share_right_by_compound", "structure_unreadable", "verdict",
              *(f"{part}_{what}" for part, what in PARTS)]
    with (args.out / "known-check.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    detail = {"units": result["states"], "lists": {
        list_id: {"by": [{"tier": t, "acquisition": a, "instrument_class": c, "right": r, "spectra": n}
                         for (t, a, c, r), n in sorted(cell["by"].items())],
                  "wrong_by_ontology": cell["wrong_ontology"].most_common(20)}
        for (list_id, _, _), cell in sorted(result["cells"].items())}}
    (args.out / "known-check.json").write_text(json.dumps(detail, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"units": result["states"], "lists": table}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
