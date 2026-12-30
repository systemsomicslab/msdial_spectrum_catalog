"""tools/ms2_neighbours on invented spectra: the score against the reference kernel of this package, the search against comparing every pair,
each condition of the rule with a case that passes and one that fails, and the whole way through the four programmes."""
import contextlib
import io
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

try:
    import numpy as np
    import pandas as pd
except ImportError:
    raise unittest.SkipTest("numpy and pandas are needed for tools/ms2_neighbours")

from msdial_spectrum_catalog.similarity_mn import MnPrep, Spectrum, modified_cosine, preprocess

TOOL = Path(__file__).resolve().parents[1] / "tools" / "ms2_neighbours"
sys.path.insert(0, str(TOOL))
# Plain Python here: compiled code would start the numba threads of this process, and numba then refuses every later change of their number,
# which other tools and their tests make. MS2_NEIGHBOURS_TEST_NUMBA=1 tests the compiled code (this file alone).
_numba = sys.modules.get("numba")
if os.environ.get("MS2_NEIGHBOURS_TEST_NUMBA") != "1":
    sys.modules["numba"] = None
try:
    import count_neighbours
    import find_neighbours
    import mark_coeluting
    import neighbour_rule as R
    import node_tables
    import rare_fragments
    import spectrum_search as S
finally:
    if _numba is not None:
        sys.modules["numba"] = _numba
    elif sys.modules.get("numba", 0) is None:
        del sys.modules["numba"]
    sys.path.remove(str(TOOL))

PREP = MnPrep(rel=1.0, above=0.025, frame=0.0, pow=0.5, precwin=17.0)
NOTHING = np.zeros(200_000, np.float32)                 # no spectrum has any fragment: every peak is rare


def pack(spectra):
    """[(precursor, {m/z: intensity})] by ascending precursor -> precursors, off, m/z, intensity."""
    spectra = sorted(spectra, key=lambda x: x[0])
    peaks = [sorted(p.items()) for _, p in spectra]
    off = np.r_[0, np.cumsum([len(p) for p in peaks])].astype(np.int64)
    return (np.array([p for p, _ in spectra], float), off, np.array([z for p in peaks for z, _ in p], np.float32), np.array([w for p in peaks for _, w in p], np.float32))


def common(table, values, share=0.1):
    """Make these fragments (or losses) common, 0.03 Da to both sides."""
    t = table.copy()
    for v in values:
        b = int(v / S.BIN)
        t[max(b - 3, 0):b + 4] = share
    return t


def invented(n, seed=5):
    """Families of spectra: 8 fragments that stay and 6 that move with the precursor, common small ions and noise."""
    g = np.random.default_rng(seed)
    small, out = np.round(g.uniform(60, 200, 12), 3), []
    families = [(np.sort(g.uniform(60, 600, 14)), g.uniform(10, 100, 14)) for _ in range(6)]
    for i in range(n):
        f, w = families[i % 6]
        p = 700 + 14.01565 * int(g.integers(0, 12)) + 1.37 * (i % 6) + g.normal(0, 0.001)
        z = np.r_[f[:8], p - (720 - f[8:]), small[g.random(12) < 0.7], g.uniform(60, p - 20, 6)]
        z = z + g.normal(0, 0.003, len(z))
        out.append((p, dict(zip(z, np.r_[w * g.uniform(0.7, 1.4, 14), g.uniform(0.2, 25, len(z) - 14)]))))
    return pack(out), small


class Score(unittest.TestCase):
    def test_equal_to_the_reference_kernel(self):
        (p, off, mz, it), small = invented(24)
        fragment = common(NOTHING, small)
        o, z, w = S.clean(p, off, mz, it)
        spectra = [preprocess(Spectrum(p[i], tuple((float(x), float(y)) for x, y in zip(mz[off[i]:off[i + 1]], it[off[i]:off[i + 1]]))), PREP) for i in range(len(p))]
        self.assertEqual([len(s.peaks) for s in spectra], np.diff(o).tolist())
        shifted = 0
        for i in range(len(p)):
            for j in range(i + 1, len(p)):
                e = modified_cosine(spectra[i], spectra[j], tol=R.TOLERANCE, assign="greedy")
                s, m, r = S.compare(p[i], z[o[i]:o[i + 1]], w[o[i]:o[i + 1]], p[j], z[o[j]:o[j + 1]], w[o[j]:o[j + 1]], R.TOLERANCE, fragment, NOTHING, R.RARE)
                self.assertAlmostEqual(s, e.score, places=5)
                self.assertEqual(m, e.matched_peak_count)
                a, b, d, n = spectra[i].peaks, spectra[j].peaks, p[i] - p[j], 0
                for x, y in e.details["pairs"]:
                    move = abs(a[x][0] - b[y][0]) > R.TOLERANCE and abs(a[x][0] - b[y][0] - d) <= R.TOLERANCE + 1e-6
                    shifted += move
                    n += move or fragment[int(a[x][0] / S.BIN)] < R.RARE
                self.assertEqual(r, n)
        self.assertGreater(shifted, 50)

    def test_cleaning(self):
        o, z, w = S.clean(*pack([(500.0, {100.0: 100.0, 110.0: 0.9, 120.0: 1.1, 483.5: 50.0, 482.9: 50.0, 500.02: 30.0, 516.0: 80.0})]))
        self.assertEqual([round(float(x), 1) for x in z], [100.0, 120.0, 482.9])      # below 1 %, within 17 Da of the precursor and above it: out
        self.assertAlmostEqual(float((w ** 2).sum()), 1.0, places=5)


class Search(unittest.TestCase):
    def test_no_pair_is_lost_and_none_is_added(self):
        (p, off, mz, it), small = invented(60)
        fragment = common(NOTHING, small)
        o, z, w = S.clean(p, off, mz, it)
        every = {}
        for i in range(len(p)):
            for j in range(i + 1, len(p)):
                every[i, j] = S.compare(p[i], z[o[i]:o[i + 1]], w[o[i]:o[i + 1]], p[j], z[o[j]:o[j + 1]], w[o[j]:o[j + 1]], R.TOLERANCE, fragment, NOTHING, R.RARE)
        for name, rule in R.RULES.items():
            want = {k for k, (s, m, r) in every.items() if s >= rule.cosine and m >= rule.matched and r >= rule.rare}
            d, _ = S.neighbours(p, off, mz, it, fragment, NOTHING, rule, threads=3, step=17, room=5)          # room too small: the step is repeated
            self.assertEqual(set(zip(d.a.tolist(), d.b.tolist())), want, name)
            self.assertGreater(len(want), 50)
            self.assertLess(len(want), len(every) / 3)

    def test_input_is_checked(self):
        with self.assertRaises(ValueError):
            S.neighbours([500.0, 400.0], [0, 0, 0], [], [], NOTHING, NOTHING, R.RULES["A"])
        with self.assertRaises(ValueError):
            S.neighbours([400.0], [0, 0], [], [], NOTHING, NOTHING, R.Rule(0.7, 6, 0))
        self.assertEqual(len(S.neighbours([], [0], [], [], NOTHING, NOTHING, R.RULES["A"])[0]), 0)


FRAGMENTS = {100.05 + 37.013 * i: 50.0 + i for i in range(8)}


def pair(other=None, dp=28.0313, fragment=NOTHING, loss=NOTHING, rule="B", one=None, precursor=600.4):
    d, _ = S.neighbours(*pack([(precursor, one or FRAGMENTS), (precursor + dp, other or FRAGMENTS)]), fragment, loss, R.RULES[rule], threads=1)
    return d


class Conditions(unittest.TestCase):
    def test_similar_spectra_are_neighbours(self):
        d = pair()
        self.assertEqual((len(d), d.matched[0], d.rare_matched[0]), (1, 8, 8))
        self.assertAlmostEqual(d.cosine[0], 1.0, places=5)
        self.assertAlmostEqual(d.difference[0], 28.0313, places=6)

    def test_common_fragments_alone_make_no_neighbours(self):
        f = sorted(FRAGMENTS)
        self.assertEqual(len(pair(fragment=common(NOTHING, f), rule="A")), 0)
        one_rare = common(NOTHING, f[:-1])
        self.assertEqual(len(pair(fragment=one_rare, rule="A")), 1)
        self.assertEqual(len(pair(fragment=one_rare, rule="B")), 0)
        self.assertEqual(len(pair(fragment=common(NOTHING, f, 0.0019), rule="B")), 1)               # just below the limit

    def test_a_shifted_match_is_judged_by_its_loss(self):
        dp, losses = 28.0313, [60.02 + 31.017 * i for i in range(8)]
        one, two = ({p - x: 50.0 + x for x in losses} for p in (600.4, 600.4 + dp))
        self.assertEqual(len(pair(two, dp, one=one)), 1)
        self.assertEqual(len(pair(two, dp, one=one, fragment=common(NOTHING, list(one)))), 1)       # the fragments may be common
        self.assertEqual(len(pair(two, dp, one=one, loss=common(NOTHING, losses), rule="A")), 0)

    def test_number_of_matched_peaks(self):
        f = dict(sorted(FRAGMENTS.items())[:5])
        self.assertEqual(len(pair(f, one=f, rule="A")), 0)
        f = dict(sorted(FRAGMENTS.items())[:6])
        self.assertEqual(len(pair(f, one=f, rule="B")), 1)

    def test_cosine(self):
        noise = {410.0 + 5.3 * i: 60.0 for i in range(5)}
        self.assertEqual(len(pair({**FRAGMENTS, **noise}, one={**FRAGMENTS, **noise}, rule="B")), 1)
        d = pair({**FRAGMENTS, **noise}, rule="A")
        self.assertEqual(len(d), 1)
        self.assertLess(d.cosine[0], 0.8)
        self.assertEqual(len(pair({**FRAGMENTS, **noise}, rule="B")), 0)

    def test_precursor_difference(self):
        self.assertEqual(len(pair(dp=399.9)), 1)
        self.assertEqual(len(pair(dp=400.1)), 0)
        self.assertTrue(pair(dp=0.005).same_mass[0])
        self.assertFalse(pair(dp=0.02).same_mass[0])


class RareFragments(unittest.TestCase):
    def test_shares(self):
        spectra = [(500.0 + 0.5 * i, {100.005: 50.0, 100.009: 40.0, 200.005 + 10 * i: 100.0, 300.005: 50.0}) for i in range(4)] + [(600.0, {100.005: 10.0, 150.0: 5.0})]
        fragment, loss, n = rare_fragments.shares(*pack(spectra))
        self.assertEqual(n, 4)                                              # the last one has two peaks
        self.assertAlmostEqual(fragment[30000], 1.0)
        self.assertAlmostEqual(fragment[30001], 1.0)                        # the bin beside it
        self.assertAlmostEqual(fragment[30002], 0.0)
        self.assertAlmostEqual(fragment[20000], 0.25)
        self.assertAlmostEqual(fragment[10000], 5 / 4)                      # two peaks of one bin count once; every spectrum is counted
        self.assertAlmostEqual(loss[int((500.0 - 300.005) / S.BIN)], 0.25)


class Adducts(unittest.TestCase):
    ION, KNOWN = [1, 1, 1, 1, 1, -1, -1, 1], [1, 1, 0, 0, 0, 0, 0, 0]
    ROWS = [(0, "[M+NH4]+", 1, 1), (0, "[M+H]+", 0, 0),                                     # the trusted annotation decides
            (1, "[M+H]+", 1, 1), (1, "[M+Na]+", 1, 1),                                      # two adducts under it: not known
            (2, "[M+H]+", 0, 0), (2, "[M+H]+", 0, 0),                                       # the default is no evidence
            (3, "[M+Na]+", 0, 0), (3, "[M+H]+", 0, 0),                                      # half of the spectra: known
            (4, "[M+Na]+", 0, 0), (4, "[M+H]+", 0, 0), (4, "[M+H]+", 0, 0),                 # one of three: not known
            (5, "[M+FA-H]-", 0, 0),                                                         # another spelling
            (6, "[M+HCOO]-", 0, 1), (6, "[M-H]-", 0, 0),                                    # comes with a suggested name: not used
            (7, "[M+Na]+", 0, 0), (7, "[M+K]+", 0, 0)]                                      # two that disagree
    WANT = ["[M+NH4]+", "", "", "[M+Na]+", "", "[M+HCOO]-", "", ""]

    def test_known_adduct_of_a_node(self):
        self.assertEqual(list(R.node_adducts(self.ION, self.KNOWN, *map(list, zip(*self.ROWS)))), self.WANT)

    def test_from_the_columns_of_lipid_series(self):
        n = pd.DataFrame(dict(ion=self.ION, mz=500.0, rule_class=["PC"] + [""] * 7, rule_misfit=0, lib_tier=["", "strict"] + [""] * 6, lib_fit=["", "yes"] + [""] * 6, lib_name=["", "x"] + [""] * 6))
        s = pd.DataFrame([dict(node=i, adduct=a, name="x" if name else "", tier=("rule" if i == 0 else "strict") if ok else "", fit="yes" if ok else "") for i, a, ok, name in self.ROWS])
        self.assertEqual(list(node_tables.adducts_of_spectra(n, s)), self.WANT)
        f = node_tables.facts(n)
        self.assertEqual((f.known.tolist()[:3], f.lipid.tolist()[:3], f.unknown.tolist()[:3]), ([True, True, False], [True, False, False], [False, False, True]))

    def test_state(self):
        self.assertEqual(list(R.adduct_state(["[M+H]+", "[M+H]+", "", ""], ["[M+H]+", "[M+Na]+", "[M+H]+", ""])), ["same", "different", "unknown", "unknown"])


class Coelution(unittest.TestCase):
    def test_same_run_and_time(self):
        ptr, run, rt = np.array([0, 2, 3, 4]), np.array([0, 1, 1, 0]), np.array([5.0, 7.0, 7.05, 5.3])
        out = mark_coeluting.coeluting(np.array([0, 0, 1]), np.array([1, 2, 2]), ptr, run, rt, R.COELUTION)
        self.assertEqual(out.tolist(), [True, False, False])                                # one run and 0.05 min; one run and 0.3 min; no common run


class Programmes(unittest.TestCase):
    """From a node folder to the counts. Tables go through pickle, so pyarrow is not needed."""
    def run_all(self, folder, *more):
        def run(module, *args):
            with mock.patch.object(sys, "argv", [module.__name__, *args]), contextlib.redirect_stdout(io.StringIO()):
                module.main()
        out = os.path.join(folder, "result", "n")
        with mock.patch.object(pd, "read_parquet", lambda p, columns=None: pd.read_pickle(p)[columns] if columns else pd.read_pickle(p)), mock.patch.object(pd.DataFrame, "to_parquet", lambda self, p: self.to_pickle(p)):
            run(rare_fragments, "--nodes", folder, "--out", os.path.join(folder, "rare"))
            for name in ("pos", "neg"):                                                     # a few invented spectra say nothing about rarity: every peak is rare
                np.savez(os.path.join(folder, f"rare_{name}.npz"), fragment=NOTHING, loss=NOTHING, bin=S.BIN)
            run(find_neighbours, "--nodes", folder, "--rare", os.path.join(folder, "rare"), "--out", out, "--threads", "2", *more)
            run(mark_coeluting, "--nodes", folder, "--pairs", out)
            run(count_neighbours, "--pairs", out)
            return pd.read_parquet(out + "_pairs_pos.parquet"), pd.read_csv(out + "_counts.tsv", sep="\t").set_index(["polarity", "condition", "group"])

    def folder(self, where):
        # five nodes of one kind: a named lipid, unknown ones with the same, another and no known adduct, one that elutes with the lipid; a small one and a negative one
        n = pd.DataFrame([dict(ion=1, mz=600.4, known=True, lipid=True, adduct="[M+NH4]+"), dict(ion=1, mz=614.4157, known=False, lipid=False, adduct="[M+NH4]+"),
                          dict(ion=1, mz=628.4313, known=False, lipid=False, adduct="[M+Na]+"), dict(ion=1, mz=642.4470, known=False, lipid=False, adduct=""),
                          dict(ion=1, mz=583.3735, known=False, lipid=False, adduct=""), dict(ion=1, mz=399.0, known=False, lipid=False, adduct=""), dict(ion=-1, mz=600.4, known=False, lipid=False, adduct="")])
        n.to_pickle(os.path.join(where, "nodes.parquet"))
        peaks = sorted(FRAGMENTS.items())
        np.savez(os.path.join(where, "node_raw.npz"), off=np.arange(8) * 8, mz=np.array([z for z, _ in peaks] * 7), it=np.array([w for _, w in peaks] * 7))
        np.savez(os.path.join(where, "node_runs.npz"), ptr=np.arange(8), run=np.zeros(7, int), rt=np.array([5.0, 5.5, 6.0, 6.5, 5.02, 1.0, 5.0]))

    def test_whole_way(self):
        with tempfile.TemporaryDirectory() as d:
            self.folder(d)
            pairs, c = self.run_all(d, "--adduct")
            plain, _ = self.run_all(d)
        pd.testing.assert_frame_equal(pairs.drop(columns="adduct"), plain)                  # the adduct condition adds a column and changes nothing else
        self.assertTrue(((pairs.node_a != 6) & (pairs.node_b != 6)).all())                  # polarities stay apart
        state = {(a, b): s for a, b, s in zip(pairs.node_a, pairs.node_b, pairs.adduct)}
        self.assertEqual((state[0, 1], state[0, 2], state[0, 3]), ("same", "different", "unknown"))
        self.assertEqual(pairs[pairs.coeluting][["node_a", "node_b"]].to_numpy().tolist(), [[4, 0]])
        row = lambda condition: c.loc[("pos", condition, "unknown")]  # noqa: E731
        self.assertEqual(row("B").with_lipid, 5)
        self.assertEqual(row("B, filters").with_lipid, 3)                                   # without the co-eluting and the small one
        self.assertEqual([row(f"B, filters, adduct {s}").with_lipid for s in ("same", "different", "unknown", "same or unknown")], [1, 1, 1, 2])
        self.assertEqual(c.loc[("neg", "A", "all")].with_neighbour, 0)

    def test_table_file(self):
        peaks = sorted(FRAGMENTS.items())
        n = pd.DataFrame(dict(ion=[1, 1], mz=[600.4, 614.4157], peaks_mz=[[z for z, _ in peaks]] * 2, peaks_it=[[w for _, w in peaks]] * 2))
        with mock.patch.object(pd, "read_parquet", lambda p: n):
            q, off, mz, it = node_tables.read_nodes("table.parquet")
        self.assertTrue(q.unknown.all())
        node, t, off, mz, it = node_tables.one_polarity(q, off, mz, it, 1)
        d, t = find_neighbours.pair_table(node, t, off, mz, it, NOTHING, NOTHING, threads=1)
        self.assertEqual(d.columns.tolist(), find_neighbours.COLUMNS)
        c = count_neighbours.counts(d, t).set_index(["condition", "group"])
        self.assertEqual(c.loc[("B, precursor filter only", "unknown")].with_neighbour, 2)  # co-elution was not checked, and the row says so


if __name__ == "__main__":
    unittest.main()
