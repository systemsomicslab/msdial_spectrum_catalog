"""Licence classes, and what a pack may hold (the policy)."""
from __future__ import annotations

import dataclasses
import re

# from free to closed; an item has the strictest class of its sources
ORDER = ["open", "citation", "terms", "nc_nd", "unknown", "private"]
WHAT = {"open": "CC0, public domain or CC BY", "citation": "no licence text; the repository asks for citation", "terms": "terms of use of the repository", "nc_nd": "non-commercial or no-derivatives licence",
        "unknown": "no licence was found", "private": "rests on a private library"}
CITATION_ONLY = {"metabobank"}          # repositories without a licence text per study whose terms are free use with citation


def licence_class(repository, text):
    t = re.sub(r"[\s_-]+", " ", (text or "").strip().lower())
    if not t:
        return "citation" if (repository or "").lower() in CITATION_ONLY else "unknown"
    if re.search(r"\bnc\b|\bnd\b|non ?commercial|no ?deriv", t):
        return "nc_nd"
    if re.match(r"cc ?0|cc zero|public domain|pddl", t) or re.match(r"cc by( \d|$)", t):
        return "open"
    if "terms of use" in t:
        return "terms"
    return "unknown"


def strictest(classes):
    classes = list(classes)
    return max(classes, key=ORDER.index) if classes else "private"


@dataclasses.dataclass(frozen=True)
class Policy:
    """licences: classes of the studies whose spectra may be used. rule_names, run_shift: two things that rest on a private library only in part (see docs); both off by default."""
    form: str
    licences: tuple = ()
    rule_names: bool = False
    run_shift: bool = False

    def written(self):
        return dict(licences=list(self.licences), rule_names=self.rule_names, run_shift=self.run_shift)


LOCAL = Policy("local", tuple(ORDER[:-1]), True, True)


def shareable(licences=("open", "citation", "terms"), rule_names=False, run_shift=False):
    wrong = set(licences) - {"open", "citation", "terms", "nc_nd"}
    if wrong:
        raise ValueError("a shareable pack cannot hold studies of the class " + ", ".join(sorted(wrong)))
    return Policy("shareable", tuple(x for x in ORDER if x in licences), rule_names, run_shift)
