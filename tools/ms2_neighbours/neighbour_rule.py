"""The rule for neighbours in an MS/MS network: every limit in one place, and the adduct condition.

Two spectra of one polarity are neighbours when they are similar (modified cosine), share enough peaks, and some of the shared
peaks are rare among all spectra. Rule A is for grouping. Rule B is stricter. docs/ms2_neighbours.md says what each may be used for."""
from __future__ import annotations

from collections import namedtuple

import numpy as np
import pandas as pd

Rule = namedtuple("Rule", "cosine matched rare")
RULES = {"A": Rule(0.70, 6, 1), "B": Rule(0.80, 6, 2)}   # every pair of B is a pair of A
RARE = 0.002                   # a fragment or neutral loss is rare when fewer spectra than this share have it
TOLERANCE = 0.025              # Da, fragments
SAME_MASS = 0.01               # Da; precursors closer than this are listed apart (isomers, the same compound)
LARGEST_DIFFERENCE = 400.0     # Da, precursors
SMALLEST_PRECURSOR = 400.0     # both precursors; smaller compounds share small fragments that say little about the structure
COELUTION = 0.1                # minutes; two nodes of one run closer than this can share fragments or be two ions of one compound

DEFAULT_ADDUCT = {1: "[M+H]+", -1: "[M-H]-"}
SPELLING = {"[M+FA-H]-": "[M+HCOO]-", "[M+CHO2]-": "[M+HCOO]-", "[M+Hac-H]-": "[M+CH3COO]-", "[M+HAc-H]-": "[M+CH3COO]-",
            "[M+C2H3O2]-": "[M+CH3COO]-", "null": "", "nan": "", "None": ""}
SHARE_OF_SPECTRA = 0.5
STATES = np.array(["unknown", "same", "different"])


def adduct_text(values):
    """One spelling per adduct; an empty text means that it is not known."""
    u, i = np.unique(np.asarray(values, object).astype(str), return_inverse=True)
    return np.array([SPELLING.get(x.strip(), x.strip()) for x in u], object)[i]


def _agreed(node, adduct, n):
    """Number of rows per node, and their adduct where all of them agree."""
    g = pd.DataFrame(dict(node=node, adduct=adduct)).drop_duplicates()
    one = g.drop_duplicates("node", keep=False)
    out = np.full(n, "", object)
    out[one.node.to_numpy()] = one.adduct.to_numpy()
    return np.bincount(node, minlength=n), out


def node_adducts(ion, known, node, adduct, trusted, named):
    """The adduct of every node, '' where it is not known.

    ion, known            per node: polarity; the node has a trusted annotation
    node, adduct, trusted, named   per spectrum: its node, MS-DIAL's adduct, the spectrum carries the trusted annotation, it has any name

    A trusted annotation brings its adduct. In other nodes only spectra without any name are asked: an adduct that comes with a suggested
    name was copied from the library record. MS-DIAL writes [M+H]+ or [M-H]- when it finds nothing better, so this default is no evidence;
    another adduct is known when all that differ from the default agree and at least half of these spectra carry it."""
    ion, known, node = np.asarray(ion), np.asarray(known, bool), np.asarray(node, np.int64)
    trusted, named, text = np.asarray(trusted, bool), np.asarray(named, bool), adduct_text(adduct)
    n = len(ion)
    out = np.full(n, "", object)
    k = trusted & known[node] & (text != "")
    out[known] = _agreed(node[k], text[k], n)[1][known]
    free = ~named & ~known[node]
    total = np.bincount(node[free], minlength=n)
    k = free & (text != "") & (text != np.where(ion[node] > 0, DEFAULT_ADDUCT[1], DEFAULT_ADDUCT[-1]))
    count, agreed = _agreed(node[k], text[k], n)
    take = ~known & (count > 0) & (count >= SHARE_OF_SPECTRA * total)
    out[take] = agreed[take]
    return out


def adduct_state(a, b):
    """same, different, or unknown when one of the two is not known."""
    a, b = np.asarray(a, object), np.asarray(b, object)
    return STATES[np.where((a == "") | (b == ""), 0, np.where(a == b, 1, 2))]
