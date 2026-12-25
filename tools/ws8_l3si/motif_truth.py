"""Which motifs a known structure holds, from motif-definitions.json (needs RDKit)."""

from __future__ import annotations

import json
from pathlib import Path


class MotifTruth:
    def __init__(self):
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        self.parse = Chem.MolFromSmiles
        raw = json.loads((Path(__file__).resolve().parent / "motif-definitions.json").read_text(encoding="utf-8"))
        self.queries = {}
        for motif, item in raw["motifs"].items():
            smarts = [part for text in item["smarts"]
                      for part in (raw["fragments"][text[1:]] if text.startswith("@") else [text])]
            self.queries[motif] = [Chem.MolFromSmarts(text) for text in smarts]
            if None in self.queries[motif]:
                raise ValueError(f"unreadable SMARTS for {motif}")
        self.motifs = list(self.queries)
        self.cache: dict[str, tuple | None] = {}

    def __call__(self, smiles: str) -> tuple | None:
        """One bool per motif in the order of `motifs`; None for a missing or unreadable structure."""
        if smiles not in self.cache:
            mol = self.parse(smiles) if smiles else None
            self.cache[smiles] = None if mol is None else tuple(
                any(mol.HasSubstructMatch(query) for query in self.queries[motif]) for motif in self.motifs)
        return self.cache[smiles]
