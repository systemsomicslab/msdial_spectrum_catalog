"""Choose known spectra whose formulas MS-FINDER shall predict, to measure the formula lists as on unknown spectra.

usage: python tools/ws8_l3si/pick_known.py --states <known_states table> --out <list.tsv> [--total 6000]

Only a spectrum that some formula could make fire (`could|<id>`) needs a formula; for the others the tag is absent
under any formula, so they are counted without a run. Among these, every cell of list x fired with the library formula
or not x motif present or not x instrument class x small molecule or lipid gets the same number of compounds as far as
it has them (cells that did not fire OTHER_SHARE of it), and about PER_COMPOUND spectra of each. Wrong tags are rare
among the spectra that could fire, so without cells of their own they would hardly be drawn. A spectrum is drawn with a known probability (the largest one of its cells) against a
number taken from its key, so the draw is repeatable and weights of 1/probability give unbiased counts.
"""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from motif_truth import MotifTruth

PER_COMPOUND = 2.0
OTHER_SHARE = 0.4


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--states", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--total", type=int, default=6000)
    parser.add_argument("--max-mz", type=float, default=650.0)
    parser.add_argument("--group", default="known")
    args = parser.parse_args()
    table = pd.read_parquet(args.states)
    gated = [name for name in table if name.startswith("could|")]     # only where a list takes the precursor type
    table = table[table[gated].any(axis=1) & (table.precursor_mz < args.max_mz)
                  & (table.reference_adduct == table.adduct)].reset_index(drop=True)
    truth = MotifTruth()
    known = [truth(smiles) for smiles in table.smiles]
    cells = []
    for column in gated:
        motif = truth.motifs.index(column[6:].split(".")[0])
        holds = np.array([-1 if row is None else int(row[motif]) for row in known])
        use = np.flatnonzero(table[column].to_numpy() & (holds >= 0))
        part = table.iloc[use]
        fired = (part[f"tag|{column[6:]}"] == 1).to_numpy()
        keys = [part.tier == "LBM2", part.instrument_class, holds[use], fired]
        for (*_, hit), group in part.groupby(keys):
            size = group.groupby("compound")["compound"].transform("size").to_numpy()
            cells.append((group.index.to_numpy(), size, len(group["compound"].unique()),
                          1.0 if hit else OTHER_SHARE))

    def probability(compounds: float) -> np.ndarray:
        chance = np.zeros(len(table))
        for index, size, n, part_of in cells:
            chance[index] = np.maximum(chance[index], np.minimum(1.0, part_of * compounds / n * PER_COMPOUND / size))
        return chance

    low, high = 0.0, 5000.0
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if probability(middle).sum() <= args.total * 0.985 else (low, middle)
    chance = probability(low)
    number = np.array([int(hashlib.sha256(f"{u}:{a}".encode()).hexdigest()[:13], 16) / 16 ** 13
                       for u, a in zip(table.unit_key, table.alignment_id)])
    chosen = table[number < chance].assign(probability=chance[number < chance]).sort_values(
        ["unit_key", "alignment_id"])
    if len(chosen) > args.total:
        raise SystemExit(f"{len(chosen)} spectra drawn, more than {args.total}")
    group = args.group + "-" + chosen["mode"]
    chosen.assign(group=group)[["unit_key", "alignment_id", "group"]].to_csv(
        args.out, sep="\t", index=False, lineterminator="\n")
    chosen[["unit_key", "alignment_id", "probability"]].to_csv(
        args.out.with_name(args.out.stem + ".probability.tsv"), sep="\t", index=False, lineterminator="\n")
    print(len(chosen), "spectra of", int((chance > 0).sum()), "that could fire;", chosen["compound"].nunique(),
          "compounds; compounds per cell", round(low, 1), "; units", chosen.unit_key.nunique())
    print(chosen.groupby(["mode", "tier", "instrument_class"]).agg(
        spectra=("compound", "size"), compounds=("compound", "nunique")).to_string())


if __name__ == "__main__":
    main()
