"""Is a library record possible for the molecule that it names? A strong head group ion of another class says no: the spectrum is that of a mixture, or the name is wrong.

  python tools/lipid_proposal/foreign.py                 prints the table and how many classes of classes.tsv each entry forbids

`foreign_ions.tsv` lists ions and neutral losses of head groups: formula, the group that a molecule must hold to give it, how the entry was derived. `Judge.foreign` returns the entries that a
record shows with at least LIMIT of its strongest peak although its molecule cannot give them. A molecule can give an ion when it holds the group (GROUPS), or when a piece of it has
the same mass: at most CUTS breaks of bonds that break easily (between carbon, phosphorus or sulfur and oxygen, nitrogen or sulfur, and beside a carboxyl group; no ring, no bond between two other carbon
atoms), water lost on top, with its own chains. The same holds when a piece of one of its chains has the mass: an ion CnHm or CnHmO with an even number of electrons, for example C10H13+ (133.1012) of a
polyunsaturated chain beside ornithine (133.0972). The verifier allows more breaks, because there the question is whether an ion can come from the structure at all; here a strong ion is asked for. So isobars,
dimethyl PE and masses that cannot be told apart are no reason to drop a record.
Losses are asked only of ions of one molecule with one charge. In doubt a record stays."""
from __future__ import annotations

import functools
import os
import sys

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from rdkit import Chem  # noqa: E402

from lipid_proposal import chem, files, limits as L, structures as X  # noqa: E402

LIMIT = 0.10                          # of the strongest peak of the record, the precursor included
MOST_ATOMS = 70                       # of the molecule without its chains; larger ones are asked for the group only
_P, _POLYOL = "[#15]-[#8]", "[C;r6]([OX2])[C;r6]([OX2])[C;r6][OX2]"
GROUPS = {
    "phosphocholine": [_P + "-[#6]-[#6]-[#7]([CH3])([CH3])[CH3]"],
    "choline": ["[#8]-[#6]-[#6]-[#7]([CH3])([CH3])[CH3]"],
    "trimethylammonium": ["[#7]([CH3])([CH3])[CH3]"],
    "amine with a chain": ["[#7;!$([#7][C,S]=[O,S,N]);!$([#7]=[#6])]-[CH2]-[CH2]-[CH2]-[CH2]"],
    "trimethylammonium acid": ["[CH3][#7]([CH3])([CH3])[#6]~[#6]~[#6]~[#6](=O)[#8]", "[CH3][#7]([CH3])([CH3])[#6]~[#6]~[#6](=O)[#8]", "[CH3][#7]([CH3])([CH3])[#6][#6](=O)[#8]"],
    "glycerol ether of a trimethylammonium acid": ["[#8][#6][#6]([#8])[#6][#8][#6][#6][#6]([#6](=O)[#8])[#7]([CH3])([CH3])[CH3]", "[#8][#6][#6]([#8])[#6][#8][#6][#6]([#6](=O)[#8])[#6][#7]([CH3])([CH3])[CH3]"],
    "carnitine": ["[#7]([CH3])([CH3])([CH3])[#6][#6]([#8])[#6][#6](=O)[#8]"],
    "phosphoethanolamine": [_P + "-[CH2]-[CH2]-[#7;H1,H2,H3]"],
    "phospho-N-methylethanolamine": [_P + "-[CH2]-[CH2]-[#7;H1,H2][CH3]"],
    "phospho-N,N-dimethylethanolamine": [_P + "-[CH2]-[CH2]-[#7;H0,H1;!$([#7]([CH3])([CH3])[CH3])]([CH3])[CH3]"],
    "ethanolamine": ["[#8]-[CH2]-[CH2]-[#7;H1,H2,H3]"],
    "glycerophosphocholine": ["[#8][#6][#6]([#8])[#6][#8][#15][#8][#6][#6][#7]([CH3])([CH3])[CH3]"],
    "glycerophospho-N,N-dimethylethanolamine": ["[#8][#6][#6]([#8])[#6][#8][#15][#8][#6][#6][#7;H0,H1]([CH3])[CH3]"],
    "glycerophosphoethanolamine": ["[#8][#6][#6]([#8])[#6][#8][#15][#8][CH2][CH2][#7;H1,H2,H3]"],
    "glycerophosphoinositol": ["[#8][#6][#6]([#8])[#6][#8][#15][#8][C;r6]([C;r6][#8])[C;r6][#8]"],
    "glycerophosphoglycerol": ["[#8][#6][#6]([#8])[#6][#8][#15][#8][#6][#6]([#8])[#6][#8]"],
    "glycerol phosphate": [_P + "[CH2][CH]([#8])[CH2][#8]", _P + "[CH]([CH2][#8])[CH2][#8]"],
    "glycerol phosphate with a free hydroxyl group": [_P + "[CH2][CH]([OH])[CH2][#8]", _P + "[CH2][CH]([#8])[CH2][OH]", _P + "[CH]([CH2][OH])[CH2][#8]"],
    "phosphoserine": [_P + "-[CH2]-[CH]([#7])[#6](=O)[#8]"],
    "phosphothreonine": [_P + "-[CH]([CH3])-[CH]([#7])[#6](=O)[#8]"],
    "phosphohexose or phosphoinositol": [_P + "-[C;r6]([C;r6])[C,O;r6]", _P + "-[CH2]-[C;r6][O;r6]"],
    "phosphorus": ["[#15]"],
    "sulfate": ["[#6][#8]S(=O)(=O)[#8]"],
    "sulfate or sulfonate": ["[#6,#8]S(=O)(=O)[#8]"],
    "sulfoquinovose": ["[C;r6][CH2]S(=O)(=O)[#8]"],
    "hexose sulfate": ["[C;r6][#8]S(=O)(=O)[#8]", "[C;r6][CH2][#8]S(=O)(=O)[#8]"],
    "hexose or inositol": [_POLYOL],
    "hexosyl glycerol": ["[O;r6][C;r6]([#8][#6][#6]([#8])[#6][#8])"],
    "glucuronic acid": ["[O;r6][C;r6]C(=O)[#8]"],
    "N-acetyl amino sugar": ["CC(=O)[#7][C;r6]"],
    "sphingoid base": ["[#8,#16][#6][#6]([#7])[#6]([#8])[#6][#6]", "[#6][#6]([#7])[#6]([#8])[#6][#6][#6][#6]", "[#8][#6][#6]([#7])[#6][#6][#6][#6]"],
    "sterol": ["[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]~1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]~[#6]2~[#6]~[#6]~[#6]~[#6]~1~2"],
    "retinol": ["[#6]1([#6])([#6])[#6][#6][#6][#6]([#6])=[#6]1[#6]=[#6][#6]([#6])=[#6]"],
    "adenosine phosphate": ["[#15][#8][#6][C;r5]1[O;r5][C;r5]([#7])[C;r5][C;r5]1"],
    "adenine": ["[#6;r5]1[#7;r5]~[#6;r5]~[#6;r5]2~[#7]~[#6]~[#7]~[#6]~[#6]~2[#7]1", "c1nc2c(N)ncnc2n1"],
    "glycine": ["[#7][CH2]C(=O)[#8,#7]"],
    "alanine": ["[#7][CH]([CH3])C(=O)[#8,#7]", "[#7][CH2][CH2]C(=O)[#8,#7]", "[#7]([CH3])[CH2]C(=O)[#8,#7]"],
    "serine": ["[#7][CH]([CH2][#8])C(=O)[#8,#7]"],
    "threonine": ["[#7][CH]([CH]([CH3])[#8])C(=O)[#8,#7]"],
    "proline": ["[#7;r5][C;r5]C(=O)[#8,#7]"],
    "valine": ["[#7][CH]([CH]([CH3])[CH3])C(=O)[#8,#7]", "[#7][CH]([CH2][CH2][CH3])C(=O)[#8,#7]"],
    "leucine": ["[#7][CH]([CH2][CH]([CH3])[CH3])C(=O)[#8,#7]", "[#7][CH]([CH]([CH3])[CH2][CH3])C(=O)[#8,#7]", "[#7][CH]([CH2][CH2][CH2][CH3])C(=O)[#8,#7]"],
    "methionine": ["[#7][CH]([CH2][CH2]S[CH3])C(=O)[#8,#7]"],
    "cysteine": ["[#7][CH]([CH2][#16])C(=O)[#8,#7]"],
    "phenylalanine": ["[#7][CH]([CH2]c1ccccc1)C(=O)[#8,#7]"],
    "tyrosine": ["[#7][CH]([CH2]c1ccc([#8])cc1)C(=O)[#8,#7]"],
    "tryptophan": ["[#7][CH]([CH2]c1cnc2ccccc12)C(=O)[#8,#7]"],
    "histidine": ["[#7][CH]([CH2][#6;r5]1~[#6,#7;r5]~[#6,#7;r5]~[#6,#7;r5]~[#6,#7;r5]~1)C(=O)[#8,#7]"],
    "lysine": ["[#7][CH]([CH2][CH2][CH2][CH2][#7])C(=O)[#8,#7]"],
    "ornithine": ["[#7][CH]([CH2][CH2][CH2][#7])C(=O)[#8,#7]"],
    "arginine": ["[#7][CH]([CH2][CH2][CH2][#7]~[#6](~[#7])~[#7])C(=O)[#8,#7]"],
    "asparagine": ["[#7][CH]([CH2]C(=O)[#7])C(=O)[#8,#7]"],
    "glutamine": ["[#7][CH]([CH2][CH2]C(=O)[#7])C(=O)[#8,#7]"],
    "aspartic acid": ["[#7][CH]([CH2]C(=O)[#8])C(=O)[#8,#7]"],
    "glutamic acid": ["[#7][CH]([CH2][CH2]C(=O)[#8])C(=O)[#8,#7]"],
    "gamma-aminobutyric acid": ["[#7][CH2][CH2][CH2]C(=O)[#8,#7]", "[#7][CH]([CH2][CH3])C(=O)[#8,#7]", "[#7][CH2][CH]([CH3])C(=O)[#8,#7]", "[#7]C([CH3])([CH3])C(=O)[#8,#7]"],
    "taurine": ["[#7][CH2][CH2]S(=O)(=O)[#8]"],
    "histamine": ["[#7][CH2][CH2][#6;r5]1~[#6,#7;r5]~[#6,#7;r5]~[#6,#7;r5]~[#6,#7;r5]~1"],
    "spermidine": ["[#7][CH2][CH2][CH2][#7][CH2][CH2][CH2][CH2][#7]"],
    "tryptamine": ["[#7][CH2][CH2]c1cnc2ccccc12"],
    "tyramine": ["[#7][CH2][CH2]c1ccc([#8])cc1", "[#7][CH2][CH]([#8])c1ccccc1"],
    "phenethylamine": ["[#7][CH2][CH2]c1ccccc1"],
    "dopamine": ["[#7][CH2][CH2]c1ccc([#8])c([#8])c1"],
    "serotonin": ["[#7][CH2][CH2]c1cnc2ccc([#8])cc12"],
    "diethanolamine": ["[#7]([CH2][CH2][#8])[CH2][CH2][#8]", "[#7][CH]([CH2][#8])[CH]([#8])[CH3]"],
}


def read_table(path=None):
    """[dict(polarity, kind, value, formula, needs, derivation)]; the mass is computed from the formula."""
    out = []
    for r in files.read_tsv(path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "foreign_ions.tsv")):
        p = 1 if r["polarity"] == "+" else -1
        out.append(dict(polarity=p, kind=r["kind"], formula=r["formula"], needs=r["needs"].split("|"), derivation=r["derivation"], value=chem.mass(r["formula"]) - (p * chem.ELECTRON if r["kind"] == "ion" else 0.0)))
    return out


@functools.lru_cache(None)
def _patterns():
    out = {k: [Chem.MolFromSmarts(s) for s in v] for k, v in GROUPS.items()}
    if any(q is None for v in out.values() for q in v):
        raise ValueError("a pattern cannot be read")
    return out


def _molecule(smiles):
    x = Chem.MolFromSmiles(smiles)
    if x is not None:
        Chem.RemoveStereochemistry(x)
        for a in x.GetAtoms():
            a.SetIsotope(0)
        x = Chem.RemoveHs(x)
    return x


@functools.lru_cache(None)
def groups_of(smiles):
    x = _molecule(smiles)
    return frozenset() if x is None else frozenset(k for k, v in _patterns().items() if any(x.HasSubstructMatch(q) for q in v))


@functools.lru_cache(65536)
def fragment_masses(smiles, charge, metal=None):
    """Sorted m/z of all pieces of a molecule after at most CUTS breaks and the loss of up to WATER molecules of water; every chain counts as one atom, with its own length. None when it is too large."""
    x = _molecule(smiles)
    if x is None:
        return None
    parts = X._chain_parts(x)
    of = {i: n for n, (part, _) in enumerate(parts) for i in part}
    rest = [a.GetIdx() for a in x.GetAtoms() if a.GetIdx() not in of]
    if len(rest) + len(parts) > MOST_ATOMS or not rest:
        return None
    at = {i: n for n, i in enumerate(rest)}
    at.update({i: len(rest) + n for i, n in of.items()})
    number = len(rest) + len(parts)
    heavy, hydrogen, element = [0.0] * number, [0] * number, ["C"] * number
    for a in x.GetAtoms():
        i = at[a.GetIdx()]
        heavy[i] += chem.ATOM.get(a.GetSymbol(), a.GetMass())
        hydrogen[i] += a.GetTotalNumHs()
        element[i] = "C" if a.GetIdx() in of else a.GetSymbol()
    bonds = [(at[b.GetBeginAtomIdx()], at[b.GetEndAtomIdx()], not X.breaks_easily(b, of)) for b in x.GetBonds() if at[b.GetBeginAtomIdx()] != at[b.GetEndAtomIdx()]]
    oxygen = [1 if a == "O" else 0 for a in element]
    out = set()
    more, less = (1, 0) if charge > 0 else (0, 1)
    extra = [0.0] + ([chem.ATOM[metal] - chem.ATOM["H"], chem.ATOM[metal]] if metal else [])
    for mask in X._subgraphs(number, bonds, [], X.CUTS):          # a bond that does not break is given as one of a ring
        inside = [i for i in range(number) if mask >> i & 1]
        h = sum(hydrogen[i] for i in inside)
        low = high = h
        for a, b, _ in bonds:
            p, q = mask >> a & 1, mask >> b & 1
            if p != q:
                m = X._moves(element[a], element[b]) if p else X._moves(element[b], element[a])
                low, high = low + m[0], high + m[1]
        base = round(sum(heavy[i] for i in inside), 6)
        for w in range(min(X.WATER, sum(oxygen[i] for i in inside)) + 1):
            for n in range(max(0, low - less - 2 * w), high + more - 2 * w + 1):
                out.add(round(base - w * chem.ATOM["O"] + n * chem.ATOM["H"], 6))
    v = np.array(sorted(out)) - charge * chem.ELECTRON
    return np.unique(np.concatenate([v + e for e in extra]))


@functools.lru_cache(65536)
def chain_masses(smiles, charge):
    """Sorted m/z of the hydrocarbon ions, with one oxygen atom or none and an even number of electrons, that are not larger than the longest chain of the molecule."""
    x = _molecule(smiles)
    most = max((len(part) + len({b for _, b in ends if x.GetAtomWithIdx(b).GetSymbol() == "C"}) for part, ends in X._chain_parts(x)), default=0) if x is not None else 0
    return np.sort(np.array([12.0 * n + m * chem.ATOM["H"] + o * chem.ATOM["O"] - charge * chem.ELECTRON for n in range(2, most + 1) for m in range(1, 2 * n + 2, 2) for o in (0, 1)], float))


class Judge:
    def __init__(self, path=None, limit=LIMIT):
        self.rows, self.limit = read_table(path), limit
        lost = sorted({g for r in self.rows for g in r["needs"]} - set(GROUPS))
        if lost:
            raise ValueError("groups without a pattern: %s" % lost)

    def possible(self, smiles, row):
        """Does the molecule hold the group of this entry?"""
        return bool(groups_of(smiles) & set(row["needs"]))

    def foreign(self, smiles, polarity, precursor, mz, intensity, adduct=""):
        """Entries that this spectrum shows although the molecule cannot give them: [(row, share of the strongest peak)]."""
        mz, w = np.asarray(mz, float), np.asarray(intensity, float)
        if not len(mz) or w.max() <= 0 or Chem.MolFromSmiles(smiles) is None:
            return []
        w = w / w.max()
        mz, w = mz[w >= self.limit], w[w >= self.limit]
        form = chem.read_adduct(adduct)
        single = form is None or (form[0] == 1 and abs(form[2]) == 1)
        metal = next((e for e in X.METALS if "+" + e in (adduct or "")), None)
        out = []
        for r in self.rows:
            if r["polarity"] != polarity or self.possible(smiles, r):
                continue
            if r["kind"] == "ion":
                targets, tol = [r["value"]], float(L.tolerance(L.MEMBERS, r["value"], "TOF"))
            elif single and precursor:
                targets, tol = [precursor - r["value"]], float(L.tolerance(L.LOSSES, r["value"], "TOF", precursor))
                if "NH4" in (adduct or ""):
                    targets.append(targets[0] - chem.NH3)
            else:
                continue
            for t in targets:
                near = np.abs(mz - t) <= tol
                if near.any() and not self._own(smiles, polarity, metal, [t, *mz[near]], tol):
                    out.append((r, float(w[near].max())))
                    break
        return out

    @staticmethod
    def _own(smiles, polarity, metal, values, tol):
        for v in (fragment_masses(smiles, polarity, metal), chain_masses(smiles, polarity)):
            if v is not None and len(v):
                i = np.searchsorted(v, np.asarray(values) - tol)
                if any(k < len(v) and v[k] <= x + tol for k, x in zip(i, values)):
                    return True
        return False


def main():
    from lipid_proposal import verify as V
    judge, classes = Judge(), V.Classes()
    text = [X.fill(c["structure"]["smiles"], X.long_chains(c["chains"])) for c in classes.rows]
    for r in judge.rows:
        n = sum(judge.possible(s, r) for s in text)
        print("%s %-4s %9.4f %-16s needs %-45s %3d of %d classes hold it | %s" % ("+" if r["polarity"] > 0 else "-", r["kind"], r["value"], r["formula"], " or ".join(r["needs"]), n, len(text), r["derivation"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
