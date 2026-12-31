"""Checks the form of a class proposal: does it follow the format, does it name things that the pack holds, do its formulas fit together?

  python tools/lipid_proposal/proposal.py --pack PACK.json PROPOSAL.json ...

This is no judgement of the chemistry. Whether the ions are really there, and whether another class would explain them as well, is the task of the verification step.
Exit code 0: every proposal has the right form; 2: at least one has not."""
from __future__ import annotations

import argparse
import collections
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import chem, files, pack as packs, schema_check  # noqa: E402

ETHER = {"alkyl", "1-alkenyl"}
ONE_ION = "open: one telling ion"          # the outcome of a class with one ion or loss of its head group and chain ions
SMALL = {chem.write_formula(chem.read_formula(f)) for f in ("H2O", "H4O2", "H6O3", "NH3", "NH5O", "NH7O2", "CO", "CO2", "CH2O2", "CH2O3", "CH3", "CH4", "C2H4", "CH4O", "H2", "C2H4O2")}


def chain_unit(carbons, double_bonds):
    """The part of a formula that one chain stands for."""
    return {"C": carbons, "H": 2 * carbons - 2 * double_bonds}


def add(*parts):
    c = collections.Counter()
    for p in parts:
        for k, v in p.items():
            c[k] += v
    return {k: v for k, v in c.items() if v}


def smiles_of_chain(kind, carbons, double_bonds):
    """A plain chain: the double bonds sit behind the first single bonds, never next to each other. None when they do not fit."""
    start, n, m = {"acyl": ("C(=O)", carbons - 1, double_bonds), "1-alkenyl": ("C=C", carbons - 2, double_bonds - 1)}.get(kind, ("", carbons, double_bonds))
    if n < 0 or m < 0 or (m and 1 + 3 * m > n):
        return None
    return start + "C" * (n - 3 * m) + "C=CC" * m


def bound_to(smiles, chain):
    """Element symbol of the atom that holds a chain in a general structure ('N' for R1 in "OCCN({R1})CCO"); None when it cannot be read. Plain text, so that it works without RDKit: no chain
    stands first, so the atom is the last one before the chain that is not inside a closed branch."""
    i = smiles.find("{%s}" % chain) - 1
    while i >= 0:
        c = smiles[i]
        if c == ")":
            depth = 1
            while depth and i > 0:
                i -= 1
                depth += (smiles[i] == ")") - (smiles[i] == "(")
        elif c == "]":
            j = smiles.rfind("[", 0, i)
            m = re.match(r"\d*([A-Z][a-z]?|[a-z])", smiles[j + 1:i])
            return m[1].capitalize() if m else None
        elif c == "}":
            return None
        elif c.isalpha():
            return (smiles[i - 1:i + 1] if smiles[i - 1:i + 1] in ("Cl", "Br") else c).capitalize()
        i -= 1
    return None


def ether_chains(x):
    """Chains of a proposal that make it an ether: alkyl and 1-alkenyl chains, but for those on a nitrogen atom, which make an amine. When only building blocks are given, nobody knows the atom."""
    smiles = x["structure"].get("smiles")
    return [c["id"] for c in x["chains"] if c["type"] in ETHER and not (smiles and bound_to(smiles, c["id"]) == "N")]


def formula_of_smiles(text):
    """Element counts by RDKit; None without RDKit, 'unreadable' when the SMILES cannot be read."""
    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        return None
    RDLogger.DisableLog("rdApp.*")
    x = Chem.MolFromSmiles(text)
    if x is None:
        return "unreadable"
    c = collections.Counter(a.GetSymbol() for a in Chem.AddHs(x).GetAtoms())
    return dict(c)


def check(p, pack=None, checksum=None):
    """List of what is wrong with the form of a proposal; empty when nothing is."""
    out = schema_check.errors(p, schema_check.load("proposal.schema.json"))
    if out:
        return out
    if (p["outcome"] == "abstention") == ("proposal" in p) or ("abstention" in p) == ("proposal" in p):
        return ["$: holds a proposal and an abstention"]
    if pack is not None:
        if p["pack_id"] != pack["pack_id"]:
            out.append("$.pack_id: is another pack")
        if checksum is not None and p["pack_checksum"] != checksum:
            out.append("$.pack_checksum: is not that of the pack")
    if p["outcome"] == "abstention":
        return out
    x = p["proposal"]
    chains = {c["id"]: c for c in x["chains"]}
    if len(chains) < len(x["chains"]):
        out.append("$.proposal.chains: an id is there twice")
    for k in ("carbons", "double_bonds"):
        out += [f"$.proposal.chains: {k} of {c['id']} run from high to low" for c in x["chains"] if c[k][0] > c[k][1]]
    ions = [("diagnostic", i) for i in x["diagnostic"]] + [("chain_ions", i) for i in x["chain_ions"]] + [("absent", i) for i in x["absent"]]
    used = [("sum_formula", x["sum_formula"])] + ions + [("structure.blocks", b) for b in x["structure"].get("blocks", [])]
    for where, i in used:
        gone = sorted(set(i["chains"]) - set(chains))
        if gone:
            out.append(f"$.proposal.{where}: chains that are not described: {gone}")
    if out:
        return out
    if sorted(x["sum_formula"]["chains"]) != sorted(chains):
        out.append("$.proposal.sum_formula: does not hold every chain once")
    # formulas with the shortest chains must hold no negative count, and no part may be larger than the molecule
    least = {k: chain_unit(c["carbons"][0], c["double_bonds"][0]) for k, c in chains.items()}
    whole = add(x["sum_formula"]["fixed"], *[least[k] for k in x["sum_formula"]["chains"]])
    if any(v < 0 for v in whole.values()):
        out.append("$.proposal.sum_formula: a count is negative")
    ids = [i["id"] for _, i in ions]
    if len(set(ids)) < len(ids):
        out.append("$.proposal: an ion id is there twice")
    for where, i in ions:
        f = add(i["fixed"], *[least[k] for k in i["chains"]])
        if not f or any(v < 0 for v in f.values()):
            out.append(f"$.proposal.{where} {i['id']}: the formula is empty or has a negative count")
        elif any(v > whole.get(k, 0) for k, v in f.items() if k not in ("H", "Na", "K", "Li", "Cl", "N", "C", "O")) or f.get("C", 0) > whole.get("C", 0) + 3:
            out.append(f"$.proposal.{where} {i['id']}: is larger than the molecule")
    # two diagnostic ions that are not the same ion twice, and not only losses that most compounds show
    kinds = {(i["kind"], chem.write_formula(i["fixed"]), tuple(sorted(i["chains"]))) for i in x["diagnostic"]}
    telling = {k for k in kinds if k[2] or k[0] == "ion" or k[1] not in SMALL}
    if p["outcome"] == ONE_ION:
        if not telling:
            out.append("$.proposal.diagnostic: no ion that says something about the class")
        if not x["chain_ions"]:
            out.append("$.proposal.chain_ions: one telling ion is worth reading only together with chain ions")
    elif len(telling) < 2:
        out.append("$.proposal.diagnostic: fewer than two different ions that say something about the class")
    # an ether needs an ion of its chain: the sum formula alone is that of an ester with one carbon and one oxygen moved
    for k in ether_chains(x):
        if x["level"] not in ("L4", "L5") and not any(k in i["chains"] and (len(i["chains"]) < len(chains) or len(chains) == 1) for i in x["chain_ions"] if i["pack_items"]):
            out.append(f"$.proposal.chains: {k} is an ether chain without an ion of its own in the pack")
    smiles = x["structure"].get("smiles")
    if smiles is not None:
        if sorted(set(smiles.replace("{", " {").replace("}", "} ").split()) & {"{%s}" % k for k in chains}) != sorted("{%s}" % k for k in chains) or any(smiles.count("{%s}" % k) != 1 for k in chains):
            out.append("$.proposal.structure.smiles: does not hold every chain once")
        else:
            try_ = {k: (max(6, c["carbons"][0]), c["double_bonds"][0] if c["type"] != "1-alkenyl" else max(1, c["double_bonds"][0])) for k, c in chains.items()}
            try_ = {k: (max(n, 3 * m + 4), m) for k, (n, m) in try_.items()}
            text = smiles
            for k, (n, m) in try_.items():
                text = text.replace("{%s}" % k, smiles_of_chain(chains[k]["type"], n, m))
            f = formula_of_smiles(text)
            if f == "unreadable":
                out.append("$.proposal.structure.smiles: cannot be read")
            elif f is not None and f != add(x["sum_formula"]["fixed"], *[chain_unit(*v) for v in try_.values()]):
                out.append("$.proposal.structure.smiles: its formula is not the sum formula")
    blocks = x["structure"].get("blocks")
    if blocks and add(*[b["fixed"] for b in blocks]) != add(x["sum_formula"]["fixed"]):
        out.append("$.proposal.structure.blocks: their formulas do not add up to the sum formula")
    if pack is not None:
        series = {s["id"]: s for s in pack["series"]}
        for s in x["series"]:
            if s["series"] not in series:
                out.append(f"$.proposal.series: {s['series']} is not in the pack")
            elif s["member"] not in {m["id"] for m in series[s["series"]]["members"]}:
                out.append(f"$.proposal.series: {s['member']} is not in the pack")
            elif (chem.read_adduct(s["ion_form"]) or (0, 0, 0))[2] * series[s["series"]]["polarity"] <= 0:
                out.append(f"$.proposal.series: {s['ion_form']} cannot be read or has the wrong charge")
        for where, i in ions:
            if i["series"] not in series:
                out.append(f"$.proposal.{where} {i['id']}: {i['series']} is not in the pack")
                continue
            tracks = {t["id"] for k in ("constant", "whole", "one_chain") for t in series[i["series"]][k]}
            if set(i.get("pack_items", ())) - tracks:
                out.append(f"$.proposal.{where} {i['id']}: names tracks that the pack does not hold")
    return out


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("proposals", nargs="+")
    q.add_argument("--pack", required=True)
    a = q.parse_args(argv)
    text = files.read_text(a.pack)
    if formula_of_smiles("C") is None:
        print("RDKit is not here: no SMILES is checked")
    wrong = 0
    for f in a.proposals:
        bad = check(files.read_json(f), files.read_json(a.pack), packs.checksum(text))
        wrong += bool(bad)
        print(os.path.basename(f), "has the right form" if not bad else "has a wrong form")
        for x in bad:
            print("   ", x)
    return 2 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
