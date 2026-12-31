"""tools/lipid_series on invented data: one check that must hold and one that must fail for each test of a spectrum and of a series,
and the whole way from alignment tables to the ranked list. No measured spectrum and no library entry is used."""
import contextlib
import io
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    raise unittest.SkipTest("numpy, pandas and scipy are needed for tools/lipid_series")

TOOL = Path(__file__).resolve().parents[1] / "tools" / "lipid_series"
sys.path.insert(0, str(TOOL))
# Plain Python here. Compiled code would start the numba threads of this process, and numba then refuses every later change of NUMBA_NUM_THREADS,
# which other tools and their tests make. LIPID_SERIES_TEST_NUMBA=1 tests the compiled code (this file alone).
_numba = sys.modules.get("numba")
if os.environ.get("LIPID_SERIES_TEST_NUMBA") != "1":
    sys.modules["numba"] = None
try:
    import analysis
    import edges
    import evaluate
    import extract
    import find
    import heights
    import masses as m
    import neighbour
    import nodes
    import series as S
    import spotgates
finally:
    if _numba is not None:
        sys.modules["numba"] = _numba
    elif sys.modules.get("numba", 0) is None:
        del sys.modules["numba"]
    sys.path.remove(str(TOOL))


class Masses(unittest.TestCase):
    def test_ion_forms(self):
        self.assertAlmostEqual(m.ion_mz("C6H12O6", "[M+H]+"), 181.0707, places=3)
        self.assertAlmostEqual(m.ion_mz("C6H12O6", "[M+HCOO]-"), 225.0616, places=3)
        self.assertAlmostEqual(m.ion_mz("C6H12O6", "[M+2H]2+"), 91.0390, places=3)
        self.assertTrue(math.isnan(m.ion_mz("C6H12O6", "[M+?]+")))

    def test_form_differences_leave_out_homologues(self):
        for d in m.form_differences(1):
            self.assertFalse(m.on_lattice(d, 0.004))

    def test_class_names(self):
        self.assertEqual(m.lipid_class("PC 16:0_18:1"), "PC")
        self.assertEqual(m.lipid_class("PC O-34:1"), "PC O-")
        self.assertEqual(m.lipid_class("Cer 18:1;O2/16:0"), "Cer ;O2")
        self.assertEqual(m.lipid_class("caffeine"), "")

    def test_wrong_spacings_are_no_exchange_of_one_atom(self):
        """The chance level is worth nothing if a wrong spacing is a real difference between two compounds."""
        n, o, h = m.ATOM["N"], m.ATOM["O"], m.ATOM["H"]
        real = [0.0, m.CH2 - n, m.CH2 + m.H2 - o, o - n - 2 * h, m.CH2 - m.C13 - 12.0 - h]          # CH2 for itself, N, O (+H2), O for NH2, 13C and CH
        self.assertGreaterEqual(len(evaluate.WRONG), 5)
        for d in evaluate.WRONG:
            self.assertGreater(min(abs(abs(d) - abs(v)) for v in real), 0.0024, d)


def run_table(spots, kinds=(0, 0, 0)):
    """spots: (m/z, minutes, heights, {fragment: intensity} or None, ion form)."""
    s = pd.DataFrame([dict(aid=i, mz=x[0], rt=x[1], npk=len(x[3] or {}), ion=1 if x[4].endswith("+") else -1, file=int(np.argmax(x[2])), adduct=x[4], fit="") for i, x in enumerate(spots)])
    pk = [sorted((x[3] or {}).items()) for x in spots]
    a = dict(pmz=np.array([v for p in pk for v, _ in p]), pit=np.array([w for p in pk for _, w in p], float), heights=np.array([x[2] for x in spots], float), kinds=np.array(kinds))
    return s, a


def gates(spots, kinds=(0, 0, 0)):
    s, a = run_table(spots, kinds)
    f = spotgates.flags(spotgates.features(s, a, True), s.adduct.to_numpy())
    return {k: [bool(x) for x in v] for k, v in f.items()}


FR = {120.0812: 100.0, 240.1230: 60.0, 300.2010: 40.0}
UP = (100.0, 90.0, 80.0)


class SpectrumTests(unittest.TestCase):
    def test_clean_ion_passes(self):
        g = gates([(600.4000, 5.0, UP, FR, "[M+H]+"), (731.2, 5.0, UP, FR, "[M+H]+")])
        self.assertFalse(any(v[0] for v in g.values()), g)

    def test_isotope(self):
        def pair(k, ratio, dt=0.0):
            return gates([(600.4000, 5.0, UP, None, "[M+H]+"), (600.4 + k * m.C13, 5.0 + dt, tuple(ratio * x for x in UP), FR, "[M+H]+")])["isotope"][1]
        for k, ratio in ((1, 0.4), (2, 0.1), (3, 0.02), (4, 0.004)):
            self.assertTrue(pair(k, ratio), k)
        self.assertFalse(pair(1, 2.0))             # too strong to be the isotope
        self.assertFalse(pair(1, 0.4, dt=0.3))     # another retention time
        self.assertFalse(gates([(600.4, 5.0, UP, None, "[M+H]+"), (602.4157, 5.0, (10.0, 9.0, 8.0), FR, "[M+H]+")])["isotope"][1])          # one double bond less

    def test_isotope_of_a_neighbour_in_the_window(self):
        g = gates([(600.4000, 5.0, UP, None, "[M+H]+"), (601.2000, 5.0, (1.0, 0.9, 0.8), FR, "[M+H]+"), (601.2000, 8.0, (1.0, 0.9, 0.8), FR, "[M+H]+")])["isotope_window"]
        self.assertEqual(g, [False, True, False])

    def test_isotope_twins_of_the_fragments(self):
        twins = {**FR, **{x + m.C13: 0.95 * y for x, y in FR.items()}}
        self.assertTrue(gates([(602.4, 5.0, UP, twins, "[M+H]+")])["isotope_twins"][0])
        natural = {**FR, **{x + m.C13: 0.01 * x / 14 * y for x, y in FR.items()}}
        self.assertFalse(gates([(602.4, 5.0, UP, natural, "[M+H]+")])["isotope_twins"][0])

    def test_charge(self):
        self.assertTrue(gates([(600.4, 5.0, UP, {**FR, 700.3: 30.0}, "[M+H]+")])["charge"][0])                     # fragment above the precursor
        self.assertTrue(gates([(600.4, 5.0, UP, FR, "[M+2H]2+")])["charge"][0])
        self.assertTrue(gates([(600.4, 5.0, UP, FR, "[M+H]+"), (600.4 + m.C13 / 2, 5.0, tuple(0.6 * x for x in UP), None, "[M+H]+")])["charge"][0])
        self.assertFalse(gates([(600.4, 5.0, UP, FR, "[M+H]+"), (600.4 + m.C13, 5.0, tuple(0.3 * x for x in UP), None, "[M+H]+")])["charge"][0])

    def test_dimer(self):
        one = 300.2010
        two = 2 * (one - m.PROTON) + m.PROTON
        strong = (1000.0, 900.0, 800.0)
        self.assertTrue(gates([(two, 5.0, UP, FR, "[M+H]+"), (one, 5.0, strong, None, "[M+H]+")])["dimer"][0])
        self.assertFalse(gates([(two, 5.0, UP, FR, "[M+H]+"), (one, 6.0, strong, None, "[M+H]+")])["dimer"][0])

    def test_fragments_of_another_ion(self):
        prec, other = 600.4000, 601.1000
        loss = {other - x: y for x, y in ((18.0106, 100.0), (36.0211, 60.0), (17.0265, 40.0))}
        self.assertTrue(gates([(prec, 5.0, UP, {**loss, other: 50.0}, "[M+H]+")])["fragment_fit"][0])
        self.assertFalse(gates([(prec, 5.0, UP, {**loss, other: 50.0, prec: 80.0}, "[M+H]+")])["fragment_fit"][0])

    def test_blank(self):
        kinds = (0, 0, 0, 2, 2)
        g = gates([(600.4, 5.0, (100, 90, 80, 50, 60), FR, "[M+H]+"), (614.4, 5.0, (100, 90, 80, 5, 6), FR, "[M+H]+")], kinds)["blank"]
        self.assertEqual(g, [True, False])
        self.assertTrue(np.isnan(spotgates.blank_ratio(np.ones((2, 3)), np.zeros(3))).all())          # no blanks: not testable

    def test_neighbour_mark(self):
        big, small = (1e6, 9e5, 8e5), (1e4, 9e3, 8e3)
        a, b = 600.4000, 600.9000
        ms2 = {**FR, a: 80.0}
        back = [(300 + 7.013 * i, 1 + 0.1 * i, UP, {110.0 + 3.3 * i: 100.0, 150.0 + 2.9 * i: 50.0, 170.0 + 1.7 * i: 40.0}, "[M+H]+") for i in range(80)]
        s, arr = run_table([(a, 5.0, big, ms2, "[M+H]+"), (b, 5.0, small, ms2, "[M+H]+")] + back)
        self.assertEqual(neighbour.marks(s, arr, "Thermo", False), {1})
        s, arr = run_table([(a, 5.0, big, ms2, "[M+H]+"), (b, 5.0, small, {**FR, b: 80.0}, "[M+H]+")] + back)
        self.assertEqual(neighbour.marks(s, arr, "Thermo", False), set())


def lattice(points, start=400.0, spacing=m.CH2, ordered=True, residual=0.0):
    """Edges between all points (c, u) that differ by 1 to 4 carbon atoms."""
    mz = np.array([start + c * spacing + u * m.H2 + residual * ((c + u) % 2) for c, u in points])
    rows = []
    for i, (c, u) in enumerate(points):
        for j, (d, v) in enumerate(points):
            if mz[j] > mz[i] and 1 <= d - c <= 4 and abs(v - u) <= 3:
                rows.append((i, j, mz[j] - mz[i], d - c, v - u, mz[j] - mz[i] - (d - c) * m.CH2 - (v - u) * m.H2))
    E = {k: np.array(v) for k, v in zip(("i", "j", "d", "n", "m", "r"), zip(*rows))}
    E["up"], E["dn"] = np.full(len(rows), int(ordered)), np.full(len(rows), int(not ordered))
    return E, mz


POINTS = [(0, 0), (1, 0), (2, 0), (2, 1), (4, 0), (4, 1)]


class Series(unittest.TestCase):
    def find(self, E, mz, **k):
        return S.find(E, mz, S.tolerance(mz, np.ones(len(mz), bool)), np.ones(len(mz), bool), **k)

    def test_series_and_compositions(self):
        T = self.find(*lattice(POINTS))
        self.assertEqual(T.series.nunique(), 1)
        first = min(POINTS, key=lambda x: x[0] * m.CH2 + x[1] * m.H2)
        self.assertEqual(sorted(zip(T.c, T.u)), sorted((c - first[0], u - first[1]) for c, u in POINTS))

    def test_wrong_spacing_gives_no_series_and_is_found_only_at_its_own_value(self):
        E, mz = lattice(POINTS, spacing=m.CH2 + 0.020)
        self.assertEqual(len(self.find(E, mz)), 0)
        self.assertEqual(self.find(E, mz, delta=0.020).series.nunique(), 1)
        self.assertEqual(len(self.find(*lattice(POINTS), delta=0.020)), 0)

    def test_residuals_above_the_tolerance(self):
        self.assertEqual(len(self.find(*lattice([(0, 0), (1, 0), (2, 0), (3, 0)], residual=0.006))), 0)

    def test_three_compositions_are_not_enough(self):
        self.assertEqual(len(self.find(*lattice(POINTS[:3]))), 0)

    def test_order_of_retention_is_demanded(self):
        E, mz = lattice(POINTS, ordered=False)
        self.assertEqual(len(self.find(E, mz)), 0)
        E["dn"][:] = 0
        self.assertEqual(len(self.find(E, mz)), 0)                              # no common run
        self.assertGreater(len(self.find(E, mz, strict=False)), 0)

    def test_order_over_all_members(self):
        q = pd.DataFrame([dict(series=0, run=r, c=c, u=u, rt=5 + (0.5 * c - 0.4 * -u) * (1 if r == 0 else -1)) for r in (0, 1) for c, u in ((0, 0), (1, 0), (2, 0))])
        up, dn, n = S_order(q)
        self.assertEqual((up[0], dn[0], n[0]), (3, 3, 2))

    def test_rows_of_repeat_units(self):
        i, j = np.array([0, 1, 2]), np.array([1, 2, 3])
        self.assertEqual(list(S.rows_of_units(5, i, j, j[::-1], i[::-1])), [4, 4, 4, 4, 1])
        off = np.array([0, 5, 8])
        mz = np.array([133.0859 + 44.0262 * k for k in range(5)] + [100.0, 150.0, 194.0262])
        self.assertEqual(list(S.ladder(off, mz, np.ones(8), np.array([44.0262]), 0.004, 0.05)), [5, 2])

    def test_contaminant_table(self):
        T = S.read_contaminants()
        self.assertGreater(len(T), 50)
        for x in T:
            self.assertTrue(x["source"].isascii() and x["source"][0].isdigit(), x["name"])
            self.assertTrue(any(y["evidence"] for y in T if y["name"] == x["name"]), x["name"])
            self.assertTrue((np.diff(x["mz"]) >= 0).all())
        amide = next(x for x in T if x["name"] == "primary fatty amide" and x["form"] == "H")
        self.assertLess(np.abs(amide["mz"] - m.ion_mz("C18H35NO", "[M+H]+")).min(), 1e-4)
        self.assertTrue(S.evidence_hit("l:NH3", 1, 282.2791, np.array([265.2526]), np.array([1.0]), 0.005))
        self.assertFalse(S.evidence_hit("l:NH3", 1, 282.2791, np.array([264.2526]), np.array([1.0]), 0.005))


S_order = analysis.order


class OtherIonsOfOneCompound(unittest.TestCase):
    """The parts of the tests that ask for one mass difference and one height profile, and for random partners."""

    def test_height_profiles(self):
        rng = np.random.default_rng(3)
        x = rng.normal(10, 1, 12)
        rows = [x, x + 2 + rng.normal(0, 0.05, 12), rng.normal(10, 1, 12), np.where(np.arange(12) < 7, x, np.nan), np.full(12, 9.0)]
        ptr, h = np.arange(6) * 12, np.concatenate(rows).astype(np.float32)
        r = S.profile_r(np.zeros(5, int), np.arange(5), ptr, h)
        self.assertAlmostEqual(r[0], 1.0, places=5)
        self.assertGreater(r[1], 0.99)
        self.assertAlmostEqual(r[2], np.corrcoef(rows[0], rows[2])[0, 1], places=4)
        self.assertTrue(np.isnan(r[3]) and np.isnan(r[4]))          # present together in 7 files only; no variation

    def test_one_constant_difference(self):
        """Group 7: four compositions within 4 mDa and stray ones. Group 9: many rows, all of one composition."""
        d = np.array([57.9580, 57.9600, 12.0, 57.9571, 57.9590, 57.9700, 30.0, 20.0, 20.0001, 20.0002])
        g = np.array([7, 7, 7, 7, 7, 7, 7, 9, 9, 9])
        c = np.array([0, 1, 2, 3, 4, 5, 1, 0, 0, 0])
        t, rows = S.one_difference(g, d, c)
        self.assertEqual(t.n.to_dict(), {7: 4, 9: 1})
        self.assertAlmostEqual(t.d[7], 57.9585, places=6)
        self.assertEqual(sorted(rows[0]), [0, 1, 3, 4])
        self.assertEqual(len(S.one_difference(g[:0], d[:0], c[:0])[0]), 0)

    def test_random_partners_lie_off_the_lattice(self):
        ok = analysis.off_lattice()
        for d in (m.CH2, 2 * m.CH2, m.CH2 + m.H2, 3 * m.CH2 - m.H2, 5.0, 60.5):
            self.assertFalse(int(d * 1000) < len(ok) and ok[int(d * 1000)], d)
        for d in (15.9949, 21.5, 43.99):
            self.assertTrue(ok[int(d * 1000)], d)

    def test_share_of_random_partners(self):
        """Node 0 has the common fragments that 5 of 20 other nodes have too; node 1 has its own."""
        common, own = [81.07, 95.09, 109.10, 123.12], [401.11, 402.33, 405.77, 409.21]
        P = np.r_[600.0, 600.0, 600.0 + np.arange(20) * 1.7 + 20.3]
        allow = np.ones(60001, bool)
        peaks = [common, own] + [common if i < 5 else [150.0 + 7.3 * i + 3.1 * k for k in range(4)] for i in range(20)]
        off = np.arange(23) * 4
        M, W, N = analysis.K.top_peaks(off, np.array(peaks, np.float32).ravel(), np.ones(88))
        hit, seen = analysis.random_partners(np.array([0, 1]), np.arange(2, 22), P, M, W, N, allow, 4000, 0.015, 0.7, 4)
        self.assertEqual((list(hit), list(seen)), ([5, 0], [20, 20]))
        self.assertEqual(list(analysis.random_partners(np.array([0]), np.arange(2, 22), P, M, W, N, allow, 10, 0.015, 0.7, 4)[1]), [10])


def family_table(rows):
    f = dict(points=6, dia_negative=False, band="B", band_without_blank="C", blank_status="passed", sound_chains=True, sound_blank=True, nearest_share=0.2, nearest_score=0.8, wide=True)
    return pd.DataFrame([{**f, **x} for x in rows])


class CandidatesAndFalseShare(unittest.TestCase):
    def test_strict_set(self):
        rows = [{}, dict(band="D"), dict(band="C"), dict(dia_negative=True), dict(sound_chains=False), dict(sound_blank=False, blank_status="not tested"), dict(nearest_share=0.6), dict(nearest_share=0.6, nearest_score=0.65), dict(nearest_share=np.nan, nearest_score=np.nan)]
        self.assertEqual(list(find.candidates(family_table(rows)).strict), [True, False, True, False, False, False, False, True, True])

    def test_false_share_counts_the_families_without_a_blank(self):
        wrong = {g: dict(wrong=[1, 0, 1, 0]) for g in evaluate.BY}
        other = {k: dict(named=40, certain=4, doubtful=8) for k in ("all", "with chain ions")}
        blank = {b: dict(tested=20, at_blank_level=10 if b == "C" else 0) for b in "ABCD"}
        F = find.candidates(family_table([{}] * 10))
        r = find.false_share(F, [wrong], other, blank)["B"]
        self.assertAlmostEqual(r["false_share"], 1 - (1 - 0.05) * (1 - 0.2), places=3)          # 0.5 of 10 by chance; (4 + 8 / 2) / 40 other compounds
        F["blank_status"] = ["not tested"] * 5 + ["partly"] * 1 + ["passed"] * 4
        s = find.false_share(F, [wrong, wrong], other, blank)["B"]
        self.assertAlmostEqual(s["background"], 0.3, places=6)
        self.assertAlmostEqual(s["false_share"], 1 - 0.95 * 0.8 * 0.7, places=3)
        for x in (r, s):
            self.assertTrue(x["low"] < x["false_share"] < x["high"], x)


# ---------------------------------------------------------------- from the alignment tables to the ranked list
class Pool:
    """The programme's process pools, inside this process."""

    def __init__(self, *_, initializer=None, initargs=(), **__):
        if initializer:
            initializer(contextlib.nullcontext())

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False

    map = staticmethod(map)


ACYL = [(14, 0), (15, 0), (16, 0), (16, 1), (17, 0), (18, 0), (18, 1), (18, 2)]


def invented():
    """{class: [(formula mass, name, formula, ion form, fragments, minutes)]}: PC as the class with a rule, three classes of nobody, the fatty amides of the table."""
    out = {"PC": [], "X+": [], "X-": [], "Y+": [], "amide": []}
    for n in range(30, 38):
        for u in range(3):
            f = "C%dH%dNO8P" % (n + 8, 2 * n + 16 - 2 * u)
            z = m.ion_mz(f, "[M+H]+")
            out["PC"].append((z, "PC %d:%d" % (n, u), f, "[M+H]+", {184.0733: 100.0, 104.1070: 30.0, 86.0964: 40.0, 124.9998: 25.0, 98.9842: 20.0, z - 183.0660: 10.0}, 4 + 0.5 * (n - 30) - 0.6 * u))
    for k, (n, u) in enumerate(ACYL):
        fa, t = m.fatty_acid(n, u), 2 + 0.55 * (n - 14) - 0.7 * u
        for key, head, dt in (("X", m.mass("C10H20N2O5"), 0.0), ("Y", m.mass("C9H21N3O4"), 0.13)):
            neutral = head + fa - m.H2O
            pos = {head + m.PROTON: 100.0, head - m.H2O + m.PROTON: 60.0, head - m.NH3 + m.PROTON: 50.0, head - 2 * m.H2O + m.PROTON: 30.0, fa - m.H2O + m.PROTON: 25.0}
            out[key + "+"].append((neutral + m.PROTON, "", "", "[M+H]+", pos, t + dt))
            if key == "X":
                neg = {head - m.PROTON: 100.0, head - m.H2O - m.PROTON: 60.0, head - m.NH3 - m.PROTON: 50.0, head - 2 * m.H2O - m.PROTON: 30.0, fa - m.PROTON: 40.0}
                out["X-"].append((neutral - m.PROTON, "", "", "[M-H]-", neg, t))
        z = m.ion_mz("C%dH%dNO" % (n, 2 * n + 1 - 2 * u), "[M+H]+")
        out["amide"].append((z, "", "", "[M+H]+", {57.0699: 100.0, 71.0855: 80.0, 85.1012: 60.0, 69.0699: 50.0, 97.1012: 40.0, z - m.NH3: 30.0}, t + 0.27))
    return out


def write_table(path, rows, rng, profiles=None):
    """rows: (class, invented ion, factor of the blanks, of the height, isotope). profiles: heights of the samples per row, instead of three samples of one pattern."""
    files = [("S%d" % (k + 1), "Sample") for k in range(len(profiles[0]) if profiles else 3)] + [("B1", "Blank"), ("B2", "Blank")]
    cols = [c for c in extract.COLUMNS] + ["Candidates reference matched"]
    head = ["\t".join([""] * len(cols) + ["x"] * len(files)), "\t".join([""] * len(cols) + [t for _, t in files]), "", "", "\t".join(cols + [n for n, _ in files])]
    where = {}
    for i, (key, (z, name, f, ad, frag, t), blank, height, k) in enumerate(rows):
        z = z + k * m.C13
        x = dict.fromkeys(cols, "null")
        x.update({"Alignment ID": str(i), "Average Rt(min)": "%.3f" % t, "Average Mz": "%.5f" % (z * (1 + rng.normal(0, 3e-7))), "Metabolite name": name or "Unknown", "Adduct type": ad, "Fill %": "1", "S/N average": "50",
                  "MS/MS assigned": "True", "MS/MS matched": "True" if name else "False", "Evidence source": "RuleBased" if name else "null", "Formula": f or "null", "Reference m/z": "%.5f" % z if name else "null",
                  "Isotope tracking weight number": "0", "Comment": "", "MS1 isotopic spectrum": "null", "MS/MS spectrum": " ".join("%.5f:%d" % (a, 1000 * b) for a, b in sorted(frag.items())), "Spectrum reference file name": "S1"})
        h = [height * v for v in (profiles[i] if profiles else (1.0, 0.8, 0.9))] + [height * blank] * 2
        head.append("\t".join([x[c] for c in cols] + ["%.1f" % v for v in h]))
        where[i] = (key, k)
    path.parent.mkdir(parents=True)
    path.write_text("\n".join(head) + "\n", encoding="utf-8")
    return where


class OnDisk(unittest.TestCase):
    """Alignment tables in a temporary folder and all steps on them, without pyarrow and without other processes."""

    @classmethod
    def setUpClass(cls):
        if cls is OnDisk:
            raise unittest.SkipTest("base class")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.tmp.name)
        cls.data = str(cls.dir / "data")
        Path(cls.data).mkdir()
        cls.where, runs, ctx = {}, [], {}
        cls.tables(runs, ctx)
        (cls.dir / "valid.json").write_text(json.dumps(runs), encoding="utf-8")
        (Path(cls.data) / "context.json").write_text(json.dumps(ctx), encoding="utf-8")
        read = lambda p, columns=None: pd.read_pickle(p)[columns] if columns else pd.read_pickle(p)  # noqa: E731
        cls.patches = [mock.patch.object(pd, "read_parquet", read), mock.patch.object(pd.DataFrame, "to_parquet", lambda self, p: self.to_pickle(p)),
                       mock.patch.object(extract.cf, "ProcessPoolExecutor", Pool)]
        for p in cls.patches:
            p.start()
        cls.call(extract, "--runs", str(cls.dir / "valid.json"), "--out", cls.data)
        cls.call(nodes, "--out", cls.data, "--threads", "1")
        cls.call(heights, "--out", cls.data)
        cls.call(edges, "--out", cls.data, "--threads", "1")
        cls.call(find, "--out", cls.data, "--to", str(cls.dir / "result"))
        cls.D = analysis.Data(cls.data)

    @classmethod
    def tearDownClass(cls):
        for p in cls.patches:
            p.stop()
        cls.tmp.cleanup()

    @classmethod
    def add(cls, runs, ctx, acc, unit, pol, species, rows, rng, profiles=None):
        base, key = cls.dir / acc / unit / "output" / "Align-1", acc + "-" + unit
        cls.where[key] = write_table(base.with_name("Align-1_Height.txt"), rows, rng, profiles)
        runs.append(dict(unit_key=key, accession=acc, repository="demo", catalog_unit_id=key, campaign="demo", ion_mode=pol, instrument="Q Exactive", workspace=str(base.parent.parent), align_msp=[[str(base) + ".mdmsp"]]))
        ctx[key] = dict(accession=acc, title="", chromatography="Reversed phase", species=[species], mode="DDA", raw=".raw")

    @staticmethod
    def call(module, *args):
        with mock.patch.object(sys, "argv", [module.__name__, *args]), contextlib.redirect_stdout(io.StringIO()):
            module.main()


class WholeWay(OnDisk):
    @classmethod
    def tables(cls, runs, ctx):
        I, rng = invented(), np.random.default_rng(1)
        for acc, unit, keys, pol, species in (("DEMO1", "a", ("PC", "X+", "Y+", "amide"), "Positive", "Escherichia coli"), ("DEMO1", "b", ("X-",), "Negative", "Escherichia coli"),
                                              ("DEMO2", "c", ("PC", "X+", "Y+", "amide"), "Positive", "Homo sapiens")):
            rows = [(k, x, 1.0 if k[0] == "Y" else 0.01, 1e6, 0) for k in keys for x in I[k]] + [(k, x, 0.01, 1e5, 2) for k in keys if k == "X+" for x, (_, u) in zip(I[k], ACYL) if u == 0]          # M+2 of the saturated members
            cls.add(runs, ctx, acc, unit, pol, species, rows, rng)

    def test_counts(self):
        j = json.loads((Path(self.data) / "nodes.json").read_text())
        self.assertEqual(j["ms2"], sum(len(v) for v in self.where.values()))
        self.assertEqual(j["nodes_neg"], len(ACYL))
        n = self.D.nodes
        self.assertEqual(int((n.rule_class == "PC").sum()), 24)
        self.assertEqual(int(n["size"][n.rule_class == "PC"].min()), 2)          # the same MS/MS in two studies is one node

    def test_only_the_unknown_class_is_left_and_is_one_family(self):
        F = pd.read_csv(self.dir / "result" / "families.tsv", sep="\t")
        self.assertEqual(len(F), 1)
        r = F.iloc[0]
        self.assertTrue(r.both_polarities and r.chain_evidence)
        self.assertEqual((r.studies, r.compositions), (2, len(ACYL) - 1))          # 18:2 has no neighbour whose order of retention can be predicted
        self.assertEqual(r.organisms, "bacteria 1, human 1")
        self.assertEqual((r.blank_status, bool(r.dia_negative), bool(r.close_class), bool(r.strict)), ("passed", False, False, True))
        M = pd.read_csv(self.dir / "result" / "family_members.tsv.gz", sep="\t")
        self.assertEqual({self.where[u][a] for u, a in zip(M.unit_key, M.alignment_id)}, {("X+", 0), ("X-", 0)})          # the way back to run and peak
        self.assertEqual(len(M), 3 * (len(ACYL) - 1))

    def test_every_other_series_falls_by_its_own_test(self):
        R = pd.read_pickle(self.dir / "result" / "series.parquet")
        self.assertEqual(sorted(R.fails), ["", "", "blank", "contaminant"])
        D = self.D
        for off, more in ((("blank",), 1), (("contaminant",), 1), (("isotope", "isotope_twins"), 1), (("retention",), 0)):
            r = analysis.analyse(D, 1, D.unknown, off=off)[0]
            self.assertEqual(int(r.passes.sum()), 1 + more, off)

    def test_wrong_spacings_give_nothing(self):
        for d in evaluate.WRONG[::3]:
            for p in (1, -1):
                self.assertEqual(len(analysis.analyse(self.D, p, self.D.unknown, d)[1]), 0)

    def test_a_hidden_class_is_found_again(self):
        H = evaluate.hidden(self.D, lambda *x: None)
        self.assertEqual(list(H.cls), ["PC"])
        self.assertTrue(H.found[0])
        self.assertEqual((H.recall[0], H.own_share[0]), (1.0, 1.0))

    def test_joining_needs_the_right_mass_and_time(self):
        D = self.D
        found = {p: analysis.analyse(D, p, D.unknown)[:2] for p in (1, -1)}
        n = lambda **k: len(set(analysis.families(D, found, **k)[0].values()))  # noqa: E731
        self.assertEqual((n(), n(mass_shift=0.0113), n(rt_shift=0.45)), (1, 2, 2))

    def test_same_input_same_result(self):
        self.call(find, "--out", self.data, "--to", str(self.dir / "again"))
        for f in ("families.tsv", "family_members.tsv.gz", "gates.json", "joins.tsv"):
            self.assertEqual((self.dir / "result" / f).read_bytes(), (self.dir / "again" / f).read_bytes(), f)

    def test_background_where_a_blank_exists(self):
        """X passes the blanks, Y is at their level: one of the two families that can be tested."""
        r = evaluate.background(self.D, lambda *x: None)
        self.assertEqual(r["bands"]["all"], dict(tested=2, at_blank_level=1))
        self.assertEqual(r["series_of_named_lipids"], dict(tested=1, at_blank_level=0))

    def test_false_share_in_the_table(self):
        for what in ("non-lipid", "background"):
            self.call(evaluate, "--out", self.data, "--to", str(self.dir / "share"), "--what", what)
        p = self.dir / "share" / "chance.json"
        p.write_text(json.dumps(dict(bands={g: dict(wrong=[0, 1, 0, 0]) for g in evaluate.BY})), encoding="utf-8")
        self.call(find, "--out", self.data, "--to", str(self.dir / "share"), "--chance", str(p), str(p), "--non-lipid", str(p.with_name("non_lipid.json")), "--background", str(p.with_name("background.json")))
        F = pd.read_csv(p.with_name("families.tsv"), sep="\t")
        self.assertAlmostEqual(F.false_share[0], 0.25, places=3)          # one family; a quarter of a family by chance; its blank was tested
        self.assertTrue(F.false_share_low[0] < 0.25 < F.false_share_high[0])

    def test_lipid_neighbours(self):
        """Pairs of a member of X with PC: counted under rule B, apart in time, above m/z 400, and without two different known adducts."""
        D = self.D
        found = {p: analysis.analyse(D, p, D.unknown)[:2] for p in (1, -1)}
        T = find.summarise(D, found, analysis.families(D, found)[0])[3]
        n = np.unique(T.node[T.polarity == 1])
        x, low = [int(v) for v in n if D.lead_mz[v] >= 400][:4], [int(v) for v in n if D.lead_mz[v] < 400][:1]
        pc = int(np.flatnonzero(D.rule == "PC")[0])
        rows = [(x[0], pc, True, False), (pc, x[1], True, False), (x[2], pc, False, False), (x[3], pc, True, True)] + [(v, pc, True, False) for v in low]
        e = pd.DataFrame(rows, columns=["node_a", "node_b", "rule_B", "coeluting"])
        e.to_parquet(str(self.dir / "n_edges_pos.parquet"))
        e[:0].to_parquet(str(self.dir / "n_edges_neg.parquet"))
        r = find.lipid_neighbours(D, T, str(self.dir)).iloc[0]
        self.assertEqual((r.neighbour_members, r.neighbour_members_same_adduct, r.neighbour_classes), (2, 0, "PC 2"))          # [M+H]+ of an unnamed ion is what MS-DIAL writes when it knows nothing
        s = pd.read_pickle(Path(self.data) / "spec.parquet")
        for adducts, expected in ((("[M+Na]+", "[M+H]+"), (1, 0)), (("[M+Na]+", "[M+Na]+"), (2, 1))):
            t = s.assign(adduct=s.adduct.astype(str))
            t.loc[t.node == x[0], "adduct"], t.loc[t.node == pc, "adduct"] = adducts
            with mock.patch.object(pd, "read_parquet", lambda p, columns=None: t[columns] if "spec" in str(p) else pd.read_pickle(p)[columns]):
                r = find.lipid_neighbours(D, T, str(self.dir)).iloc[0]
            self.assertEqual((r.neighbour_members, r.neighbour_members_same_adduct), expected, adducts)


ODD = 57.9371          # Da, a difference that no entry of masses.FORMS gives


class OtherIonsWholeWay(OnDisk):
    """Ten files with a height profile of their own for every compound. Z: another ion of PC. Q: at the times of PC and with one mass difference to it, but with heights of its own.
    U and V: two ions of one unknown compound. W: a series of a few common fragments that many other ions have too."""

    @classmethod
    def tables(cls, runs, ctx):
        rng, rows, profiles, own = np.random.default_rng(4), [], [], {}

        def add(key, compound, x, name="", formula=""):
            z, frag, t = x
            own.setdefault(compound, np.exp(rng.normal(0, 0.8, 10)))
            rows.append((key, (z, name, formula, "[M+H]+", frag, t), 0.0, 1e6, 0))
            profiles.append(list(own[compound] * np.exp(rng.normal(0, 0.05, 10)) * (1.0 if key in ("PC", "U") else 0.2)))

        def five(start):
            return {start + 13.1 * k + 0.0137 * k * k: 100.0 - 15 * k for k in range(5)}
        for z, name, f, _, frag, t in invented()["PC"]:
            add("PC", name, (z, frag, t), name, f)
            if name.endswith(":0"):
                add("Z", name, (z + ODD, five(201.111), t))
                add("Q", "Q" + name, (z + ODD + 41.3, five(222.222), t))
        for n in range(7):
            z, t = 450.3121 + n * m.CH2, 3.1 + 0.5 * n
            add("U", "U%d" % n, (z, five(133.313), t))
            add("V", "U%d" % n, (z + ODD, five(151.515), t))
            add("W", "W%d" % n, (z + 101.37, five(99.099), t + 0.21))
        for n in range(25):
            add("common", "c%d" % n, (520.0 + 5.077 * n + 0.11 * (n % 7), five(99.099), 1.0 + 0.31 * n))
        cls.add(runs, ctx, "DEMO3", "a", "Positive", "Homo sapiens", rows, rng, profiles)
        cls.add(runs, ctx, "DEMO3", "b", "Negative", "Homo sapiens", [("X-", x, 0.0, 1e6, 0) for x in invented()["X-"]], rng)

    def kind(self, T):
        """Series -> class of the invented rows."""
        w, aid = self.where["DEMO3-a"], self.D.rows.aid.to_numpy()
        return {s: w[aid[self.D.rptr[g.node.iloc[0]]]][0] for s, g in T.groupby("series")}

    def series(self, **k):
        R, T, _ = analysis.analyse(self.D, 1, self.D.unknown, **k)
        return {c: R.loc[s] for s, c in self.kind(T).items()}

    def test_another_ion_of_a_named_class(self):
        r = self.series()
        self.assertTrue({"Z", "Q", "U", "V", "W"} <= set(r))
        self.assertEqual([bool(r[x].ion_of_named_class) for x in "ZQUV"], [True, False, False, False])
        self.assertFalse(r["Z"].other_ion_form)          # not in the list of ion forms
        self.assertEqual(r["Z"].named_class, "PC")
        self.assertAlmostEqual(r["Z"].named_class_difference, ODD, places=3)
        self.assertGreater(r["Q"].profile_tested, 3)          # Q co-elutes with PC too, but its heights are its own
        self.assertFalse(self.series(rt_shift=0.17)["Z"].ion_of_named_class)
        self.assertFalse(self.series(hide=("PC",))["Z"].ion_of_named_class)

    def test_two_ions_of_one_unknown_compound_are_one_family(self):
        D = self.D
        R, T, _ = analysis.analyse(D, 1, D.unknown)
        R["passes"], kind = True, self.kind(T)

        def together(**k):
            fam, joins = analysis.families(D, {1: (R, T)}, **k)
            sets = {}
            for (_, s), f in fam.items():
                sets.setdefault(f, set()).add(kind[s])
            return {"".join(sorted(v)) for v in sets.values()}, {x[2] for x in joins}
        self.assertTrue({"Q", "UV", "W"} <= together()[0], together())
        self.assertEqual(together()[1], {"companion"})
        self.assertTrue({"U", "V"} <= together(rt_shift=0.17)[0])
        with mock.patch.object(S, "PROFILE_R", 1.1):
            self.assertEqual(together()[1], set())

    def test_unspecific_spectra(self):
        self.D._alike[:] = -1
        self.assertFalse(self.series()["W"].unspecific)          # fewer than 1,000 random nodes: not tested
        self.D._alike[:] = -1
        with mock.patch.object(analysis, "RANDOM_LEAST", 10):
            r = self.series()
        self.D._alike[:] = -1
        self.assertTrue(r["W"].unspecific)
        self.assertGreater(r["W"].alike_by_accident, analysis.UNSPECIFIC)
        self.assertEqual([bool(r[x].unspecific) for x in "ZQUV"], [False] * 4)

    def test_measured_basis_of_the_limits(self):
        r = evaluate.limits(self.D, lambda *x: None)
        self.assertEqual(r["two ion forms of one lipid"]["pairs"], 0)
        self.assertGreaterEqual(r["unnamed nodes on the lattice of a node"]["mean"], 1)


if __name__ == "__main__":
    unittest.main()
