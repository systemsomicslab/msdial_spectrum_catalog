"""Every limit in one place. The reasons stand in docs/lipid_proposal.md; the values are written into each pack.

"Orbitrap" and "TOF" are the two classes of mass accuracy; every other instrument counts as TOF."""
from __future__ import annotations

import numpy as np

# (Da, ppm): the larger of the two holds. For losses the ppm refer to the precursor
SPECTRA = {"Orbitrap": (0.002, 12.0), "TOF": (0.005, 25.0)}          # one fragment in several spectra of a member
MEMBERS = {"Orbitrap": (0.002, 8.0), "TOF": (0.005, 20.0)}           # one fragment in several members
LOSSES = {"Orbitrap": (0.002, 5.0), "TOF": (0.005, 10.0)}            # one loss in several members
FORMULA_ION = {"Orbitrap": (0.0015, 7.0), "TOF": (0.004, 15.0)}
FORMULA_LOSS = {"Orbitrap": (0.002, 3.5), "TOF": (0.004, 7.0)}
PRECURSOR = {"Orbitrap": 3.0, "TOF": 5.0}                            # ppm, two precursors of one run
PRECURSOR_RANGE = (0.002, 0.004)                                     # Da

LEAST_PEAK, BELOW_PRECURSOR = 0.01, 1.5          # of the strongest fragment; Da
SHARE_OF_SPECTRA = 0.5                           # a consensus ion is in at least half of the spectra
DDA_IS_ENOUGH = 2                                # so many data dependent spectra replace the data independent ones
SHARE_OF_MEMBERS, LEAST_MEMBERS = 0.6, 3         # an ion or a loss of the whole family
TRACK_PEAK, CHAIN_PEAK = 0.02, 0.05              # of the strongest fragment
CARBON_STEPS, HYDROGEN_STEPS = 2, 4             # between two neighbouring positions of a track: most fatty acids of lipids are even, so the next one is two carbon atoms away
OUTSIDE = 1 / 3                                  # of the members must have the ion outside its most common position
SHARE_OF_A_TYPE = 0.5                            # a chain type is named for a track when it explains at least half of its ions
LEAST_COMPOSITIONS, LEAST_CARBONS = 4, 2         # what a series is
SAME_TIME, SAME_TIME_STUDY = 0.05, 0.1           # min; one run, two runs of one study
CORRELATION, FILES = 0.9, 8                      # log heights of two ions of one compound
ONE_DIFFERENCE = 0.004                           # Da, a constant difference between two series
ELEMENTS = {"N": 6, "O": 20, "P": 3, "S": 2, "Na": 1, "Cl": 1}
LEAST_DBE = {"ion": -0.5, "loss": -2.0}
PRINTED_FORMULAS = 300
NEIGHBOUR_MZ = 400.0
BLANK_LEVEL = 1 / 3
RUN_ERROR = {k: v[1] for k, v in FORMULA_ION.items()}          # ppm: a run whose MS/MS masses are off by more than the limit of a formula cannot carry one
RUN_IONS = 5                                     # ions of known formula that a run must show before its error counts as measured
OFF = 1 - SHARE_OF_MEMBERS                       # when more members than this are off, an ion can be missing from the share of the members that it needs
TWO_BELOW, TWO_BELOW_HEIGHT = 0.5, 0.5           # share of the spectra of a member; the M+2 of a lipid is at most half as tall as its M


def accuracy(instrument_class):
    return "Orbitrap" if instrument_class == "Orbitrap" else "TOF"


def tolerance(table, value, classes, base=None):
    """Da per value; classes: 'Orbitrap' or 'TOF' per value (or one for all); base: the m/z that the ppm refer to (the precursor, for a loss)."""
    value = np.asarray(value, float)
    base = value if base is None else np.asarray(base, float)
    orbitrap = np.asarray(classes) == "Orbitrap"
    a, b = table["Orbitrap"], table["TOF"]
    return np.where(orbitrap, np.maximum(a[0], base * a[1] * 1e-6), np.maximum(b[0], base * b[1] * 1e-6))


def written():
    """The limits as they stand in a pack."""
    return {"same_fragment_in_spectra": SPECTRA, "same_fragment_in_members": MEMBERS, "same_loss_in_members": LOSSES, "formula_of_an_ion": FORMULA_ION, "formula_of_a_loss": FORMULA_LOSS,
            "least_peak": LEAST_PEAK, "share_of_spectra": SHARE_OF_SPECTRA, "share_of_members": SHARE_OF_MEMBERS, "least_members": LEAST_MEMBERS, "steps_of_a_track": [CARBON_STEPS, HYDROGEN_STEPS], "outside_the_common_position": round(OUTSIDE, 3), "track_peak": TRACK_PEAK, "chain_peak": CHAIN_PEAK,
            "elements": ELEMENTS, "correlation": CORRELATION, "files": FILES, "same_time_min": SAME_TIME, "blank_level": round(BLANK_LEVEL, 3), "run_error_ppm": RUN_ERROR, "members_off": round(OFF, 3)}
