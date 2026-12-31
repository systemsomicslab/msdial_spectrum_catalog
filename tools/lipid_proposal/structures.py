"""Structures of lipid classes by RDKit: the core without its chains, the building blocks after hydrolysis, the pieces that can break off.

A general structure is a SMILES with {R1}, {R2} for the chains (proposal.schema.json). Two structures are the same class when their cores are equal: every hydrocarbon chain
of at least CHAIN carbon atoms is replaced by a mark; stereo and the charge of oxygen are left out. How a proposal counts its chains (a sphingoid base as one chain, or as a
tail on three carbon atoms) then makes no difference."""
from __future__ import annotations

import collections
import functools
import itertools

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolHash

from . import chem
from .proposal import add, smiles_of_chain

RDLogger.DisableLog("rdApp.*")
CHAIN = 5                       # carbon atoms without a hetero atom beside them; an acetyl or butyryl group stays a part of the core
END, LINK, VINYL = 1, 2, 3      # isotope numbers of the marks: a chain with one end, a piece of a chain between two groups, a chain bound by a double bond
CUTS, WATER = 3, 2              # a fragment is a piece after at most so many breaks (an opened ring is one), and may lose so many molecules of water more
# what a whole chain holds more than its unit CnH(2n-2m), without the atom that it is bound to
MORE = {"acyl": {"O": 1, "H": -1}}
OTHER = {"H": 1}
METALS = ("Na", "K", "Li")


def read(smiles):
    """Molecule without stereo and isotopes, oxygen anions protonated; None when RDKit does not accept it."""
    x = Chem.MolFromSmiles(smiles) if smiles else None
    if x is None:
        return None
    Chem.RemoveStereochemistry(x)
    for a in x.GetAtoms():
        a.SetIsotope(0)
        if a.GetFormalCharge() == -1 and a.GetSymbol() in ("O", "S"):
            a.SetFormalCharge(0)
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(False)
    Chem.SanitizeMol(x)
    return Chem.RemoveHs(x)


def fill(smiles, chains):
    """The SMILES with a chain in every {R}; chains: {id: (type, carbons, double bonds)}. None when one does not fit."""
    for k, (kind, n, m) in chains.items():
        text = smiles_of_chain(kind, n, m)
        if text is None:
            return None
        smiles = smiles.replace("{%s}" % k, text)
    return smiles


def long_chains(proposal_chains):
    """Chains long enough to be recognised, as an example for a class."""
    return {c["id"]: (c["type"], 16, 1 if c["type"] == "1-alkenyl" else 0) for c in proposal_chains}


def _chain_parts(x):
    inside = {a.GetIdx() for a in x.GetAtoms() if a.GetSymbol() == "C" and not a.IsInRing() and a.GetFormalCharge() == 0 and all(b.GetSymbol() == "C" for b in a.GetNeighbors())}
    out, seen = [], set()
    for s in sorted(inside):
        if s in seen:
            continue
        part, todo = {s}, [s]
        while todo:
            for b in x.GetAtomWithIdx(todo.pop()).GetNeighbors():
                if b.GetIdx() in inside and b.GetIdx() not in part:
                    part.add(b.GetIdx())
                    todo.append(b.GetIdx())
        seen |= part
        ends = [(i, b.GetIdx()) for i in sorted(part) for b in x.GetAtomWithIdx(i).GetNeighbors() if b.GetIdx() not in part]
        if len(part) >= CHAIN and 1 <= len(ends) <= 2:
            out.append((part, ends))
    return out


def core_mol(x):
    x = read(x) if isinstance(x, str) else x
    if x is None:
        return None
    parts = _chain_parts(x)
    if not parts or sum(len(p) for p, _ in parts) == x.GetNumHeavyAtoms():
        return None
    w = Chem.RWMol(x)
    for part, ends in parts:
        double = any(x.GetBondBetweenAtoms(i, j).GetBondTypeAsDouble() == 2 for i, j in ends)
        a = Chem.Atom(0)
        a.SetIsotope(LINK if len(ends) == 2 else VINYL if double else END)
        i = w.AddAtom(a)
        for _, outside in ends:
            if w.GetBondBetweenAtoms(i, outside) is None:
                w.AddBond(i, outside, Chem.BondType.SINGLE)
    for i in sorted({i for part, _ in parts for i in part}, reverse=True):
        w.RemoveAtom(i)
    m = w.GetMol()
    Chem.SanitizeMol(m)
    return m


@functools.lru_cache(None)
def core(smiles):
    """Canonical SMILES of the molecule with every chain replaced by a mark; None without a chain, without a rest, or when it cannot be read."""
    m = core_mol(smiles)
    return None if m is None else Chem.MolToSmiles(m)


@functools.lru_cache(None)
def key(core_smiles):
    """Text by which two cores are compared: the same for tautomers of hetero atoms (imidazole, guanidine)."""
    x = Chem.MolFromSmiles(core_smiles) if core_smiles else None
    if x is None:
        return None
    for a in x.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetAtomicNum({END: 85, LINK: 86, VINYL: 87}[a.GetIsotope()])          # elements that no lipid holds, because the hash forgets isotopes
            a.SetIsotope(0)
    return rdMolHash.MolHash(x, rdMolHash.HashFunction.HetAtomTautomer)


def general(core_smiles):
    """(SMILES with {R1}, {R2} ..., types of the chains) of a core, in the way of a proposal; None when a chain lies between two groups or the core is nothing but its chain."""
    w = Chem.RWMol(Chem.MolFromSmiles(core_smiles))
    kinds, gone = [], []
    for a in [a for a in w.GetAtoms() if a.GetAtomicNum() == 0]:
        if a.GetIsotope() == LINK:
            return None
        c = a.GetNeighbors()[0]
        others = [b for b in c.GetNeighbors() if b.GetIdx() != a.GetIdx()]
        hetero = [b for b in others if b.GetSymbol() in ("O", "N", "S") and w.GetBondBetweenAtoms(b.GetIdx(), c.GetIdx()).GetBondTypeAsDouble() == 1]
        oxo = [b for b in others if b.GetSymbol() == "O" and w.GetBondBetweenAtoms(b.GetIdx(), c.GetIdx()).GetBondTypeAsDouble() == 2]
        a.SetAtomMapNum(len(kinds) + 1)
        kind, drop, to = "tail", [], None
        if c.GetSymbol() == "C" and not c.IsInRing() and len(oxo) == 1 and len(hetero) == 1 and len(others) == 2:
            kind, drop, to = "acyl", [c.GetIdx(), oxo[0].GetIdx()], hetero[0].GetIdx()
        elif c.GetSymbol() == "C" and not c.IsInRing() and not oxo and len(hetero) == 1 and len(others) == 1:
            kind, drop, to = "1-alkenyl" if a.GetIsotope() == VINYL else "alkyl", [c.GetIdx()], hetero[0].GetIdx()
        a.SetIsotope(0)
        kinds.append(kind)
        if to is not None:
            w.AddBond(a.GetIdx(), to, Chem.BondType.SINGLE)
            w.RemoveBond(a.GetIdx(), c.GetIdx())
            gone += drop
    for i in sorted(gone, reverse=True):
        w.RemoveAtom(i)
    m = w.GetMol()
    try:
        Chem.SanitizeMol(m)
    except ValueError:
        return None
    if Chem.GetFormalCharge(m) == 1:          # a zwitterion: the acid group is written as an anion
        for hit in m.GetSubstructMatches(_ACID):
            m.GetAtomWithIdx(hit[0]).SetFormalCharge(-1)
            m.GetAtomWithIdx(hit[0]).SetNumExplicitHs(0)
            Chem.SanitizeMol(m)
            break
    text = with_marks(m)
    return (text, kinds) if text else None


def with_marks(m):
    """SMILES of a molecule whose chains are atoms with a map number, as {R1}, {R2}: no chain stands first, so its text begins at the atom that is bound."""
    start = next((a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() != 0), None)
    if start is None:
        return None
    s = Chem.MolToSmiles(m, rootedAtAtom=start, canonical=False)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            s = s.replace("[*:%d]" % a.GetAtomMapNum(), "{R%d}" % a.GetAtomMapNum())
    return s


def core_of_class(smiles, chains):
    """Core of a general structure. chains: as in a proposal."""
    text = fill(smiles, long_chains(chains))
    return core(text) if text else None


_ACID = Chem.MolFromSmarts("[OX2H1][P,S,$(C=O)]")


# ---- building blocks: what is left after water has opened every ester, amide, phosphate, sulfate and glycoside bond
_BONDS = [("[CX3](=[OX1])-!@[OX2,NX3;!$([OX2H]);!$([NX3H2])]", 0, 2), ("[PX4]-!@[OX2;!$([OX2H])]", 0, 1), ("[SX4](=O)(=O)-!@[OX2;!$([OX2H])]", 0, 3), ("[CX4;R](-@[OX2;R])-!@[OX2;!$([OX2H])]", 0, 2)]
_BONDS = [(Chem.MolFromSmarts(s), i, j) for s, i, j in _BONDS]


@functools.lru_cache(None)
def building_blocks(core_smiles):
    """Sorted tuple of canonical SMILES of the blocks of a core."""
    x = Chem.MolFromSmiles(core_smiles)
    cut = {}
    for q, i, j in _BONDS:
        for hit in x.GetSubstructMatches(q):
            cut.setdefault(frozenset((hit[i], hit[j])), hit[i])          # the first atom gets the new hydroxyl group
    w = Chem.RWMol(x)
    for pair, takes in cut.items():
        a, b = sorted(pair)
        w.RemoveBond(a, b)
        w.AddBond(takes, w.AddAtom(Chem.Atom(8)), Chem.BondType.SINGLE)
        other = b if takes == a else a
        w.GetAtomWithIdx(other).SetNoImplicit(False)
    m = w.GetMol()
    Chem.SanitizeMol(m)
    return tuple(sorted(Chem.MolToSmiles(m).split(".")))


def formula_of_block(smiles):
    """Element counts of a building block without a chain."""
    return dict(collections.Counter(a.GetSymbol() for a in Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms()))


# ---- pieces: which formulas can break off
def _subgraphs(atoms, bonds, rings, cuts):
    """{bit mask of a connected piece: least number of breaks}. A ring opens with two bonds, counted as one break."""
    ring_bonds = [set(r) for r in rings]
    acyclic = [i for i, (_, _, ring) in enumerate(bonds) if not ring]
    pairs = sorted({tuple(sorted(p)) for r in ring_bonds for p in itertools.combinations(sorted(r), 2)})
    moves = [(i,) for i in acyclic] + pairs
    near = collections.defaultdict(list)
    for i, (a, b, _) in enumerate(bonds):
        near[a].append((b, i))
        near[b].append((a, i))

    def split(mask, without):
        """Pieces of the mask when these bonds are gone; None when it does not fall apart."""
        a = bonds[without[0]][0]
        seen, todo = 1 << a, [a]
        while todo:
            for b, i in near[todo.pop()]:
                if i not in without and mask >> b & 1 and not seen >> b & 1:
                    seen |= 1 << b
                    todo.append(b)
        rest = mask & ~seen
        return (seen, rest) if rest else None
    best = {(1 << atoms) - 1: 0}
    level = list(best)
    for k in range(1, cuts + 1):
        new = []
        for mask in level:
            for m in moves:
                if all(mask >> bonds[i][0] & 1 and mask >> bonds[i][1] & 1 for i in m):
                    for piece in split(mask, m) or ():
                        if piece not in best:
                            best[piece] = k
                            new.append(piece)
        level = new
    return best


HEAVY = ("C", "N", "O", "P", "S", "F", "Cl", "Br", "I", "Si")


def _key(counts, chains):
    return tuple(counts.get(e, 0) for e in HEAVY), tuple(sorted(chains))


class Pieces:
    """Formulas that a general structure can give. table: {(heavy atoms, chains): (fewest, most hydrogen atoms) of the neutral piece}, without the units CnH(2n-2m) of the chains."""

    def __init__(self, table):
        self.table = table

    def explains(self, fixed, chains, charge):
        """Is this ion (its formula with the charge, without the units of its chains) a piece? charge: 1 or -1. The charge is a hydrogen atom more or less, an open bond, or a
        metal ion. Up to WATER molecules of water may be gone on top."""
        n = {e: v for e, v in fixed.items() if e not in METALS}
        metal = any(fixed.get(e) for e in METALS)
        more, less = (1, 0) if charge > 0 and not metal else (0, 1)
        h = n.pop("H", 0)
        for w in range(WATER + 1):
            r = self.table.get(_key(dict(n, O=n.get("O", 0) + w), chains))
            if r and r[0] - less <= h + 2 * w <= r[1] + more:
                return True
        return False


def _moves(inside, outside):
    """Hydrogen atoms that a side of a broken bond may lose or win. The hetero atom keeps the electrons and may take one; carbon and phosphorus become a cation or a double bond.
    Between two carbon atoms, or carbon and sulfur or phosphorus, both ways are open."""
    soft = {"O", "N"}
    if inside in soft:
        return (0, 1)
    if outside in soft:
        return (-1, 0)
    return (-1, 1)


def breaks_easily(b, chains=()):
    """Is this a bond between carbon, phosphorus or sulfur and oxygen, nitrogen or sulfur, or one beside a carboxyl or carbonyl group? No ring, no bond between two other carbon atoms.
    chains: atoms that belong to a chain; a chain does not leave its carboxyl group."""
    if b.IsInRing() or b.GetBondTypeAsDouble() != 1:
        return False
    x, y = b.GetBeginAtom(), b.GetEndAtom()
    if {x.GetSymbol(), y.GetSymbol()} & {"O", "N", "S"}:
        return True
    return not (x.GetIdx() in chains or y.GetIdx() in chains) and any(a.GetSymbol() == "C" and any(q.GetBondTypeAsDouble() == 2 and q.GetOtherAtom(a).GetSymbol() == "O" for q in a.GetBonds()) for a in (x, y))


def breaks_beside(b):
    """Two kinds of bonds between carbon atoms that break as easily. Benzylic: the bond that leads away from an aromatic ring, one atom further out (alkylresorcinols, m/z 123.044; a chain may hang on it).
    Retro-aldol: between a carbon atom with a free hydroxyl group and one that holds nitrogen or stands beside a carbonyl group (formaldehyde from N-acyl serine or a ceramide)."""
    if b.IsInRing() or b.GetBondTypeAsDouble() != 1:
        return False
    x, y = b.GetBeginAtom(), b.GetEndAtom()
    if {x.GetSymbol(), y.GetSymbol()} - {"C", "*"} or x.GetIsAromatic() or y.GetIsAromatic():
        return False
    for a, o in ((x, y), (y, x)):
        beside = [q for q in a.GetNeighbors() if q.GetIdx() != o.GetIdx()]
        if a.GetSymbol() == "C" and any(q.GetIsAromatic() for q in beside):
            return True
        if any(q.GetSymbol() == "O" and q.GetDegree() == 1 and q.GetTotalNumHs() == 1 for q in beside):
            for q in o.GetNeighbors():
                if q.GetSymbol() == "N" or (q.GetIdx() != a.GetIdx() and any(e.GetBondTypeAsDouble() == 2 and e.GetOtherAtom(q).GetSymbol() == "O" for e in q.GetBonds() if q.GetSymbol() == "C")):
                    return True
    return False


def _pieces_of_smiles(smiles, kinds, easy=False):
    text, number = smiles, {}
    for i, k in enumerate(sorted(kinds), 1):
        text = text.replace("{%s}" % k, "[*:%d]" % i)
        number[i] = k
    x = Chem.MolFromSmiles(text)
    if x is None:
        return None
    element, heavy, hydrogen, chain = [], [], [], []
    for a in x.GetAtoms():
        k = number.get(a.GetAtomMapNum()) if a.GetAtomicNum() == 0 else None
        chain.append(k)
        c = dict(MORE.get(kinds[k], OTHER)) if k else {a.GetSymbol(): 1}
        hydrogen.append(c.pop("H", 0) if k else a.GetTotalNumHs())
        heavy.append(c)
        element.append("C" if k else a.GetSymbol())
    tails = {i for i, k in enumerate(chain) if k and kinds[k] == "tail"}
    # with easy, a bond that does not break stands as a bond of a ring that never opens, and a ring opens at bonds that are not aromatic only
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), not (breaks_easily(b, tails) or breaks_beside(b)) if easy else b.IsInRing()) for b in x.GetBonds()]
    rings = [[i for i in r if not (easy and x.GetBondWithIdx(i).GetIsAromatic())] for r in x.GetRingInfo().BondRings()]
    out = {}
    for mask in _subgraphs(x.GetNumAtoms(), bonds, rings, CUTS):
        at = [i for i in range(x.GetNumAtoms()) if mask >> i & 1]
        c = collections.Counter()
        for i in at:
            c.update(heavy[i])
        h = sum(hydrogen[i] for i in at)
        low = high = h
        for a, b, _ in bonds:
            p, q = mask >> a & 1, mask >> b & 1
            if p != q:
                m = _moves(element[a], element[b]) if p else _moves(element[b], element[a])
                low, high = low + m[0], high + m[1]
        key = _key(c, [chain[i] for i in at if chain[i]])
        was = out.get(key, (low, high))
        out[key] = (min(low, was[0]), max(high, was[1]))
    return out


def _pieces_of_blocks(blocks):
    """Every group of blocks. Which of them are neighbours is not known, nor which side keeps the oxygen of a bond."""
    out = {}
    for r in range(1, len(blocks) + 1):
        for some in itertools.combinations(blocks, r):
            c = collections.Counter(add(*[b["fixed"] for b in some]))
            chains, h = [k for b in some for k in b["chains"]], c.pop("H", 0)
            for o in ((0,) if r == len(blocks) else (-1, 0, 1)):
                key = _key(dict(c, O=c.get("O", 0) + o), chains)
                low, high = out.get(key, (10 ** 6, -10 ** 6))
                out[key] = (min(low, h - 2 + min(0, 2 * o)), max(high, h + 2 + max(0, 2 * o)))
    return out


def pieces(proposal, easy=False):
    """Pieces of the structure of a proposal; None when its SMILES cannot be read. easy: after breaks of bonds that break easily only (breaks_easily, breaks_beside, a ring that is not aromatic); building blocks are such pieces already."""
    x = proposal["structure"]
    kinds = {c["id"]: c["type"] for c in proposal["chains"]}
    t = _cached(x["smiles"], tuple(sorted(kinds.items())), easy) if x.get("smiles") else _pieces_of_blocks(x["blocks"])
    return None if t is None else Pieces(t)


@functools.lru_cache(4096)
def _cached(smiles, kinds, easy=False):
    return _pieces_of_smiles(smiles, dict(kinds), easy)


def signature(fixed):
    """What stays of a sum formula when CH2 and the number of double bonds are left open: hetero atoms, and rings and double bonds outside the chains."""
    f = collections.Counter(fixed)
    unsaturation = (2 * f["C"] + 2 + f["N"] + f["P"] - f["H"] - f["F"] - f["Cl"] - f["Br"] - f["I"]) / 2
    return tuple((e, f[e]) for e in ("N", "O", "P", "S", "F", "Cl", "Br", "I") if f[e]), unsaturation


def fixed_of_class(smiles, chains):
    """Sum formula of a general structure without the units of its chains, and its text with long chains; (None, text) when it cannot be read."""
    from .proposal import chain_unit, formula_of_smiles
    example = long_chains(chains)
    text = fill(smiles, example)
    f = formula_of_smiles(text) if text else None
    if not isinstance(f, dict):
        return None, text
    return add(f, *[{e: -v for e, v in chain_unit(n, m).items()} for _, n, m in example.values()]), text


def mass_shift(ion_form):
    """(mass added to the molecule, element counts added) of an ion form of one molecule with charge 1; None when it is another kind."""
    a = chem.read_adduct(ion_form)
    if not a or a[0] != 1 or abs(a[2]) != 1:
        return None
    return a[1], a[2]
