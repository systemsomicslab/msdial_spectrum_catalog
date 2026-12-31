"""tools/lipid_proposal on invented data: a made-up lipid class, made-up studies, and prepared answers in place of a proposer.
No measured spectrum, no library entry and no real study is used, and nothing here or in the tool contacts a language model."""
import contextlib
import copy
import io
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest import mock

try:
    import numpy as np
    import pandas as pd
except ImportError:
    raise unittest.SkipTest("numpy and pandas are needed for tools/lipid_proposal")

TOOLS = Path(__file__).resolve().parents[1] / "tools"
sys.path.insert(0, str(TOOLS))
try:
    from lipid_proposal import build, chem, evidence, files, guard, inputs, limits, licences, pack, page, proposal, run_errors, schema_check, spectra
finally:
    sys.path.remove(str(TOOLS))

E_MASS = chem.ELECTRON
# the invented class: a head group that does not exist, two acyl chains, seen as [M-H]-
FIXED = {"C": 8, "H": 17, "N": 1, "O": 11, "S": 1}          # of the neutral molecule, without the units CnH2n-2m of the chains
HEAD = {"C": 4, "H": 8, "N": 1, "O": 6, "S": 1}             # ion of the head group, charge included
LOSS = {"C": 2, "H": 5, "N": 1, "O": 2}                     # lost from every member
ACYLS = [((14, 0), (16, 0)), ((16, 0), (16, 0)), ((14, 0), (18, 1)), ((16, 0), (18, 1)), ((16, 0), (18, 0)), ((18, 1), (18, 1)), ((18, 0), (18, 1))]
STUDIES = [("INV-1", "mb_post", "CC0 1.0", "Thermo", "Q Exactive"), ("INV-2", "metabolomics_workbench", "CC BY-NC-ND", "Thermo", "Q Exactive"), ("INV-3", "metabobank", "", "SCIEX", "TripleTOF 5600")]
FA = {"H": 0, "O": 2}


def unit(n, m):
    return {"C": n, "H": 2 * n - 2 * m}


def ion(counts):
    return chem.mass_of(counts) + E_MASS          # negative charge


def neutral(chains):
    return chem.mass_of(proposal.add(FIXED, *[unit(*c) for c in chains]))


def precursor(chains):
    return neutral(chains) - chem.PROTON


def msms(chains, noise=()):
    """(m/z, height) of one spectrum of the invented class."""
    p = precursor(chains)
    out = [(ion(HEAD), 100.0), (p - chem.mass_of(LOSS), 40.0), (p, 30.0)]
    for n, m in sorted(set(chains)):
        acid = chem.mass_of(proposal.add(unit(n, m), FA))
        out += [(acid - chem.PROTON, 80.0), (p - acid, 25.0)]
    return sorted(out + list(noise))


def write_world(folder, studies=STUDIES, orders=True):
    """The tables that tools/lipid_series would make, for one family of the invented class: one run per study, and a partner ion [M+CHO2]- beside every member."""
    rng = np.random.default_rng(3)
    folder = Path(folder)
    (folder / "runs").mkdir()
    runs, context, spec, members, peaks_of_nodes, off = [], {}, [], [], [], 0
    formate = chem.mass("CH2O2")
    for r, (study, repository, licence, maker, instrument) in enumerate(studies):
        unit_key = "run%02d" % r
        cls = "Orbitrap" if maker == "Thermo" else "TOF"
        runs.append(dict(unit_key=unit_key, accession=study, repository=repository, instrument=instrument, cls=cls, shift=2.0 if r == 0 else np.nan, dup_of=-1, run=r, mode="DDA", maker=maker))
        context[unit_key] = dict(accession=study, title="invented", licence=licence, chromatography="reversed phase", species=["Inventus exemplaris"] if r != 1 else ["Fictus vulgaris"], other=dict(organ=["leaf"]), mode="DDA", raw=".raw")
        spots, mzs, its, heights = [], [], [], []
        for k, chains in enumerate(ACYLS):
            c, m = sum(x[0] for x in chains), sum(x[1] for x in chains)
            factor = 1 + (2e-6 if r == 0 else 0)
            mz, rt = precursor(chains) * factor, 5.0 + 0.4 * (c - 30) - 0.6 * m
            q = msms(chains, [(100.0 + 7 * r + k, 3.0)])          # a peak of its own in every spectrum: must not enter the consensus
            h = np.exp(rng.normal(10, 1, 12))
            aid = 10 * k
            spots.append(dict(aid=aid, mz=mz, rt=rt, npk=len(q)))
            heights.append(h)
            mzs += [x[0] * factor for x in q]
            its += [x[1] for x in q]
            spots.append(dict(aid=aid + 1, mz=mz + formate, rt=rt + 0.01, npk=0))
            heights.append(h * 0.3)
            spots.append(dict(aid=aid + 2, mz=mz + 21.5, rt=rt + 0.01, npk=0))
            heights.append(np.exp(rng.normal(10, 1, 12)))
            spec.append(dict(run=r, aid=aid, mz=mz, rt=rt, iso1=0.0108 * (c + 8), iso2=0.05, npk=len(q), adduct="[M-H]-", name="", formula="", ontology="", ik="", tier="", fit="", ion=-1, dia=False, node=k,
                             f_above=0.0, f_half_ms2=0.0, f_half_ms1=0.0, f_blank_ratio=0.01 if r == 1 else np.nan))
            members.append(dict(family=7, polarity=-1, series=1, node=k, c=c - 30, u=(c - 30) * 0 - m, alignment_id=aid, rt=rt, study=study, unit_key=unit_key, rank=1))
        t = pd.DataFrame(spots)
        t.to_pickle(folder / "runs" / (unit_key + ".parquet"))
        H = np.c_[np.array(heights), np.full((len(heights), 2), 1.0)]
        np.savez(folder / "runs" / (unit_key + ".npz"), pmz=np.array(mzs, np.float32), pit=np.array(its, np.float32), heights=H.astype(np.float32), kinds=np.r_[np.zeros(12, np.int8), [2, 2]], files=np.array(["f"] * 14))
    # one named node, a neighbour of two members; its name comes from the rules in study INV-1
    spec.append(dict(spec[0], aid=99, node=len(ACYLS), name="XY 30:0", tier="rule", fit="yes", mz=900.5))
    spec.append(dict(spec[0], aid=98, node=len(ACYLS) + 1, name="Secretamide A", tier="strict", fit="yes", mz=901.5, ontology="Glycerophosphoinventols"))
    s = pd.DataFrame(spec)
    for c in ("adduct", "name", "ontology", "tier", "fit"):
        s[c] = s[c].astype("category")
    s.to_pickle(folder / "spec.parquet")
    n = len(ACYLS) + 2
    lead = [s.index[s.node == k][0] for k in range(n)]
    rule, lib = [""] * n, [""] * n
    rule[-2], lib[-1] = "XY", "Secretamide A"
    pd.DataFrame(dict(lead=lead, ion=-1, mz=s.mz[lead].to_numpy(), rule_class=rule, rule_species=["XY 30:0" if x else "" for x in rule], lib_name=lib, lib_fit=["yes" if x else "" for x in lib],
                      lib_ontology=["Glycerophosphoinventols" if x else "" for x in lib])).to_pickle(folder / "nodes.parquet")
    pd.DataFrame(runs).to_pickle(folder / "runs2.parquet")
    (folder / "context.json").write_text(json.dumps(context), encoding="utf-8")
    pd.DataFrame(members).to_csv(folder / "members.tsv", sep="\t", index=False)
    pairs = folder / "pairs"
    pairs.mkdir()
    e = pd.DataFrame(dict(node_a=[0, 1, 2, 3], node_b=[n - 2, n - 2, n - 1, n - 2], cosine=[0.9, 0.85, 0.88, 0.95], matched=[8, 7, 9, 12], rule_B=[True, True, True, True], adduct=["unknown", "same", "unknown", "different"], coeluting=[False] * 4))
    e.to_pickle(pairs / "n_edges_neg.parquet")
    e.iloc[:0].to_pickle(pairs / "n_edges_pos.parquet")
    pd.DataFrame([dict(family=7, rank=1, points=5, band="C", strict=True, wide=False, blank_status="passed", false_share=0.2, false_share_low=0.1, false_share_high=0.4, nearest_class="XY", nearest_share=0.2, nearest_score=0.71)]).to_csv(folder / "families.tsv", sep="\t", index=False)
    (folder / "ce.tsv").write_text("unit_key\talignment_id\tce\tce_unit\tce_note\nrun00\t0\t30\tNCE\t\nrun01\t0\t20\t\tlower end of a ramp\n", encoding="utf-8")
    (folder / "private.txt").write_text("Secretamide A\nXY 30:0\n", encoding="utf-8")
    return folder


def from_pickle(path, columns=None):
    t = pd.read_pickle(path)
    return t if columns is None else t[columns]


def quiet(f, *a, **k):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        r = f(*a, **k)
    return r, out.getvalue()


FORMS = ["local", "shareable", "shareable:nc_nd", "shareable:nc_nd:rule_names:run_shift"]


class World(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        w = cls.world = write_world(cls.tmp.name)
        cls.args = ["--data", str(w), "--members", str(w / "members.tsv"), "--families", str(w / "families.tsv"), "--pairs", str(w / "pairs"), "--energies", str(w / "ce.tsv"), "--forbid", str(w / "private.txt")]
        with mock.patch.object(pd, "read_parquet", from_pickle):
            cls.code, cls.said = quiet(build.main, cls.args + ["--to", str(w / "out"), "--forms", *FORMS])
        cls.index = files.read_tsv(w / "out" / "index.tsv")
        cls.packs = {r["form"]: files.read_json(w / "out" / build.folder_of(r["form"]) / (r["pack_id"] + ".json")) for r in cls.index if r["made"] == "yes"}
        cls.studies = guard.read_studies(w / "out" / "studies.tsv")
        cls.forbidden = guard.read_forbidden([w / "private.txt"])


class Pack(World):
    def test_all_forms_are_made(self):
        self.assertEqual(self.code, 0, self.said)
        self.assertEqual([r["made"] for r in self.index], ["yes"] * 4)
        self.assertEqual({p["pack_id"] for p in self.packs.values()}, {self.index[0]["pack_id"]})

    def test_the_head_ion_is_constant_and_all_formulas_are_listed(self):
        for form, p in self.packs.items():
            k = p["series"][0]["constant"]
            self.assertAlmostEqual(k[0]["mz"], ion(HEAD), delta=0.001)
            self.assertIn(chem.write_formula(HEAD), [x["formula"] for x in k[0]["formulas"]["list"]], form)
            self.assertGreater(k[0]["formulas"]["count"], 1)          # none is chosen
            self.assertEqual([x["formula"] for x in k[0]["formulas"]["list"]], sorted(x["formula"] for x in k[0]["formulas"]["list"]))

    def test_the_constant_loss_moves_with_the_whole_lipid(self):
        w = self.packs["local"]["series"][0]["whole"]
        self.assertAlmostEqual(w[0]["loss"], chem.mass_of(LOSS), delta=0.001)
        self.assertIn(chem.write_formula(LOSS), [x["formula"] for x in w[0]["formulas"]["list"]])

    def test_the_acid_ions_move_with_one_chain(self):
        c = self.packs["local"]["series"][0]["one_chain"]
        types = {t: x for x in c for t in [y["type"] for y in x["chain_types"]]}
        self.assertIn("carboxylate", types)
        self.assertIn("loss of fatty acid", types)
        chains = {y["chain"] for p in types["carboxylate"]["positions"] for y in p["chains"]}
        self.assertEqual(chains, {"14:0", "16:0", "18:0", "18:1"})

    def test_no_track_at_wrong_spacings(self):
        s = self.packs["local"]["series"][0]
        view = [dict(id=m["id"], c=m["c"], db=m["db"], precursor=m["precursor_mz"], accuracy="Orbitrap", polarity=-1, ions=[dict(i) for i in m["ms2"]["ions"]]) for m in s["members"]]
        for d in chem.DISPLACED:
            self.assertEqual(spectra.tracks(copy.deepcopy(view), d)["one_chain"], [])
        self.assertEqual(s["one_chain_by_chance"], dict(tracks=0, tracks_highest=0))

    def test_a_peak_of_one_spectrum_is_no_consensus_ion(self):
        for m in self.packs["local"]["series"][0]["members"]:
            self.assertFalse([i for i in m["ms2"]["ions"] if i["mz"] < 130])
            self.assertTrue(all(i["share"] >= 0.5 for i in m["ms2"]["ions"]))

    def test_carbon_and_double_bonds_count_from_the_lightest_member(self):
        m = self.packs["local"]["series"][0]["members"]
        self.assertEqual((m[0]["c"], m[0]["db"]), (0, 0))
        self.assertEqual({(x["c"], x["db"]) for x in m}, {(sum(a[0] for a in c) - 30, sum(a[1] for a in c)) for c in ACYLS})

    def test_retention(self):
        r = self.packs["local"]["series"][0]["retention"]
        self.assertAlmostEqual(r["minutes_per_carbon"]["median"], 0.4, places=3)
        self.assertAlmostEqual(r["minutes_per_double_bond"]["median"], -0.6, places=3)
        self.assertAlmostEqual(r["carbons_per_double_bond"]["median"], -1.5, places=2)
        self.assertEqual(r["runs"], 3)

    def test_the_partner_ion_supports_the_ion_form(self):
        f = self.packs["local"]["series"][0]["ion_form"]
        best = f["partners"][0]
        self.assertAlmostEqual(best["difference"], -chem.mass("CH2O2"), places=3)
        self.assertIn(["[M-H]-", "[M+CHO2]-"], best["this_and_partner"])
        self.assertEqual(best["members"], len(ACYLS))
        self.assertEqual(best["members_by_chance"], 0)

    def test_links_and_library_only_in_the_local_form(self):
        a, b = json.dumps(self.packs["local"]), json.dumps(self.packs["shareable:nc_nd"])
        for word in ("run00", "Secretamide", "XY", "false_share", "alignment_id"):
            self.assertIn(word, a)
            self.assertNotIn(word, b)

    def test_a_shareable_pack_is_computed_again(self):
        free, all_ = self.packs["shareable"], self.packs["shareable:nc_nd"]
        self.assertEqual({s["accession"] for s in free["sources"]}, {"INV-1", "INV-3"})
        self.assertEqual({s["accession"] for s in all_["sources"]}, {"INV-1", "INV-2", "INV-3"})
        self.assertEqual(free["family"]["spectra"], 14)
        self.assertEqual(free["blank"]["status"], "not tested")          # only INV-2 has blanks
        self.assertEqual(all_["blank"]["status"], "above blank")
        self.assertEqual([x["name"] for x in free["occurrence"]["organisms"]], ["Inventus exemplaris"])
        self.assertEqual({m["licence"] for s in free["series"] for m in s["members"]}, {"citation"})
        self.assertEqual({m["licence"] for s in all_["series"] for m in s["members"]}, {"nc_nd"})

    def test_the_shift_of_a_run_is_used_only_where_it_is_allowed(self):
        p = precursor(ACYLS[0])
        only = lambda form: self.packs[form]["series"][0]["members"][0]["precursor_mz_high"]  # noqa: E731
        self.assertAlmostEqual(only("local"), p, delta=2e-4)
        self.assertAlmostEqual(only("shareable:nc_nd"), p * (1 + 2e-6), delta=2e-4)
        self.assertAlmostEqual(only("shareable:nc_nd:rule_names:run_shift"), p, delta=2e-4)

    def test_neighbours(self):
        n = {x["compound_class"]: x for x in self.packs["local"]["neighbours"]}
        self.assertEqual(set(n), {"XY", "Glycerophosphoinventols"})
        self.assertEqual(n["XY"]["pairs"], 2)          # the pair of two different adducts is left out
        self.assertEqual(n["XY"]["supports"], "same class or shared substructure")
        self.assertNotIn("neighbours", self.packs["shareable:nc_nd"])
        ruled = self.packs["shareable:nc_nd:rule_names:run_shift"]["neighbours"]
        self.assertEqual([x["compound_class"] for x in ruled], ["XY"])
        self.assertNotIn("names", ruled[0])

    def test_a_hidden_class_is_not_in_the_neighbours(self):
        w = self.world
        (w / "hidden.tsv").write_text("family\tclasses\n7\tXY|XY O-\n", encoding="utf-8")
        with mock.patch.object(pd, "read_parquet", from_pickle):
            quiet(build.main, self.args + ["--to", str(w / "out2"), "--forms", "local", "--hidden", str(w / "hidden.tsv")])
        p = files.read_json(w / "out2" / "local" / (self.index[0]["pack_id"] + ".json"))
        self.assertEqual([x["compound_class"] for x in p["neighbours"]], ["Glycerophosphoinventols"])

    def test_the_same_input_gives_the_same_files(self):
        w = self.world
        with mock.patch.object(pd, "read_parquet", from_pickle):
            quiet(build.main, self.args + ["--to", str(w / "again"), "--forms", *FORMS])
        a, b = [{str(f.relative_to(w / d)): f.read_bytes() for f in sorted((w / d).rglob("*.*")) if f.is_file()} for d in ("out", "again")]
        self.assertEqual(a, b)

    def test_a_family_with_too_few_allowed_compositions_is_not_made(self):
        with tempfile.TemporaryDirectory() as t:
            w = write_world(t, STUDIES[1:2])
            with mock.patch.object(pd, "read_parquet", from_pickle):
                code, _ = quiet(build.main, ["--data", str(w), "--members", str(w / "members.tsv"), "--to", str(w / "out"), "--forms", "local", "shareable"])
            rows = files.read_tsv(w / "out" / "index.tsv")
        self.assertEqual([(r["form"], r["made"]) for r in rows], [("local", "yes"), ("shareable", "no")])
        self.assertEqual(rows[1]["why_not"], "no study is allowed")
        self.assertEqual(code, 0)


class RunMasses(World):
    """Is a pack able to say whether its MS/MS masses are right?"""

    def packs_with(self, errors, name):
        t = self.world / (name + ".tsv")
        pd.DataFrame(errors, columns=["unit_key", "ions", "ppm", "spread"]).to_csv(t, sep="\t", index=False)
        with mock.patch.object(pd, "read_parquet", from_pickle):
            code, said = quiet(build.main, self.args + ["--to", str(self.world / name), "--forms", "shareable:nc_nd", "--run-errors", str(t)])
        self.assertEqual(code, 0, said)
        r = files.read_tsv(self.world / name / "index.tsv")[0]
        p = files.read_json(self.world / name / build.folder_of(r["form"]) / (r["pack_id"] + ".json"))
        return r, p["series"][0]["ms2_masses"]

    def test_the_statement(self):
        self.assertEqual(self.packs["local"]["series"][0]["ms2_masses"]["status"], "not measured")
        runs = ["run%02d" % i for i in range(len(STUDIES))]
        r, s = self.packs_with([(x, 20, 1.0, 0.5) for x in runs], "good")
        self.assertEqual((r["ms2_masses"], s["status"], s["runs_off"], s["median_ppm"]), ("reliable", "reliable", 0, 1.0))
        r, s = self.packs_with([(x, 20, 40.0, 0.5) for x in runs], "bad")
        self.assertEqual((s["status"], s["members_off"], s["median_ppm"]), ("shifted", s["members"], 40.0))

    def test_the_share_of_the_members_decides(self):
        row = lambda m, run, ppm, spread=1.0: dict(member=m, run=run, accuracy="Orbitrap", run_ppm=ppm, run_spread=spread)  # noqa: E731
        nan = float("nan")
        f = lambda rows: evidence.ms2_masses(rows)["status"]  # noqa: E731
        self.assertEqual(f([row(i, i, 30.0 if i < 4 else 0.0) for i in range(10)]), "reliable")          # an ion can still be in 60 % of the members
        self.assertEqual(f([row(i, i, 30.0 if i < 5 else 0.0) for i in range(10)]), "shifted")
        self.assertEqual(f([row(i, i, 0.0, 30.0) for i in range(10)]), "shifted")          # masses that scatter
        self.assertEqual(f([row(i, i, nan if i < 5 else 0.0) for i in range(10)]), "not measured")
        self.assertEqual(f([row(i, j, 30.0 if j == 0 else 0.0) for i in range(5) for j in range(3)]), "reliable")          # one of three spectra of a member

    def test_the_partner_two_mass_units_below(self):
        n = 12
        h = np.exp(np.random.default_rng(1).normal(10, 1, n))
        spots = dict(mz=np.array([700.5, 700.5 + 2 * chem.C13, 700.5 + chem.H2, 700.5 + 2 * chem.C13, 700.5 + 2 * chem.C13]), rt=np.array([5.0, 5.01, 5.01, 6.0, 5.02]),
                     heights=np.array([h, h * 0.1, h * 0.1, h * 0.1, h * 3]))
        q = dict(evidence.two_below([dict(key=i, spot=i) for i in range(5)], spots, "TOF"))
        self.assertEqual(q, {0: False, 1: True, 2: False, 3: False, 4: False})          # M; M+2; a member with H2 more; at another time; taller than the ion below
        spots["heights"][1] = h[::-1] * 0.1
        self.assertFalse(evidence.two_below([dict(key=1, spot=1)], spots, "TOF")[0][1])          # another height profile

    def test_the_error_of_a_run(self):
        v = chem.mass("C16H31O2") + chem.ELECTRON
        s = [(np.array([100.0, v * (1 + 20e-6)]), np.array([5.0, 10.0]))] * 6
        e = run_errors.errors_of_run(s, -1)
        self.assertEqual(len(e), 6)
        self.assertAlmostEqual(run_errors.summary(e)[0], 20.0, places=2)
        self.assertIsNone(run_errors.summary(e[:4]))


class Guard(World):
    def refuse(self, change, policy=None, form="shareable", word=""):
        p = copy.deepcopy(self.packs[form])
        change(p)
        bad = guard.check(p, self.studies, policy or licences.shareable(), self.forbidden)
        self.assertTrue(any(word in x for x in bad), bad)

    def test_good_packs_pass(self):
        self.assertEqual(guard.check(self.packs["shareable"], self.studies, licences.shareable(), self.forbidden), [])
        nc = licences.shareable(("open", "citation", "terms", "nc_nd"))
        self.assertEqual(guard.check(self.packs["shareable:nc_nd"], self.studies, nc, self.forbidden), [])
        self.assertEqual(guard.check(self.packs["shareable:nc_nd:rule_names:run_shift"], self.studies, licences.shareable(nc.licences, True, True), self.forbidden), [])

    def test_the_local_form_is_refused(self):
        bad = guard.check(self.packs["local"], self.studies, licences.shareable(("open", "citation", "terms", "nc_nd"), True, True), self.forbidden)
        for word in ("form", "links", "series_step", "names: only", "private_library", "private lists"):
            self.assertTrue(any(word in x for x in bad), word)

    def test_a_policy_wider_than_the_author_allowed_is_refused(self):
        self.refuse(lambda p: None, form="shareable:nc_nd", word="nc_nd")
        self.refuse(lambda p: None, licences.shareable(("open", "citation", "terms", "nc_nd")), form="shareable:nc_nd:rule_names:run_shift", word="rule_names")
        self.refuse(lambda p: p["policy"].update(run_shift=True), word="run_shift")

    def test_single_additions_are_refused(self):
        s = lambda p: p["series"][0]  # noqa: E731
        self.refuse(lambda p: s(p)["members"][0].update(links=[dict(unit_key="run00", alignment_id=1, node=2)]), word="links")
        self.refuse(lambda p: p.update(in_silico=[]), word="in_silico")
        self.refuse(lambda p: p.update(neighbours=[]), word="neighbours")
        self.refuse(lambda p: s(p)["members"][0].update(comment="looks like XY"), word="not part of the format")
        self.refuse(lambda p: s(p)["constant"][0].update(name="head group"), word="not part of the format")
        self.refuse(lambda p: s(p)["members"][0].update({"from": []}), word="from")
        self.refuse(lambda p: s(p)["members"][0].update({"from": ["S9"]}), word="names no source")
        self.refuse(lambda p: s(p)["members"][0].update(licence="open"), word="strictest")
        self.refuse(lambda p: p["sources"][0].update(licence="citation"), word="licence class is open")
        self.refuse(lambda p: p["sources"][0].update(accession="INV-9"), word="not in the table")
        self.refuse(lambda p: p["sources"].append(dict(id="L1", kind="private_library", licence="private", name="a library")), word="private_library")
        self.refuse(lambda p: p["occurrence"]["organisms"].append(dict(name="Secretamide A", studies=1)), word="private lists")
        self.refuse(lambda p: p["occurrence"]["organisms"].append(dict(name="Other species", studies=1)), word="metadata")
        self.refuse(lambda p: p["occurrence"]["energies"].append(dict(name="as in run 7", spectra=1, studies=1)), word="collision energy")
        self.refuse(lambda p: p["neighbours"][0].update(compound_class="named: Secretamide A"), licences.shareable(("open", "citation", "terms", "nc_nd"), True, True), "shareable:nc_nd:rule_names:run_shift", "species")
        self.refuse(lambda p: p["limits"].update(note="see D:\\library\\x"), word="path")
        self.refuse(lambda p: p["limits"].update(note="AAAAAAAAAAAAAA-BBBBBBBBBB-N"), word="InChIKey")
        self.refuse(lambda p: p["limits"].update({"0123456789abcdef0123": 1}), word="run key")
        self.refuse(lambda p: p["limits"].update(note="inventive.msp"), word="library file")

    def test_a_text_inside_a_fixed_form_is_refused(self):
        """A private name does not have to stand alone: it can follow an id, stand in the brackets of an ion form, or be the name of a source."""
        wide = licences.shareable(("open", "citation", "terms", "nc_nd"), True, True)
        name = "Secretamide A"
        places = [(p, at) for p in [self.packs["shareable:nc_nd:rule_names:run_shift"]] for at, t in guard.texts(p) if not at.endswith("(key)") and t]
        self.assertGreater(len(places), 100)
        self.assertEqual(guard.check(places[0][0], self.studies, wide, self.forbidden), [])

        def change(x, path, f):
            for k in path[:-1]:
                x = x[k]
            x[path[-1]] = f(x[path[-1]])
        for p, at in places:
            path = [int(a) if a else b for a, b in re.findall(r"\[(\d+)\]|\.([^.\[]+)", at)]
            for f in (lambda t: t + " " + name, lambda t: "[M+Secretamide]+", lambda t: "CCCCCCCC=CCC(=O)NCC(=O)O"):
                q = copy.deepcopy(p)
                change(q, path, f)
                self.assertTrue(guard.check(q, self.studies, wide, self.forbidden), at)

    def test_every_text_of_the_schema_has_a_fixed_form_or_a_rule_in_the_guard(self):
        """A new key with a free text would be a hole."""
        free, open_objects = [], []

        def walk(s, at):
            if isinstance(s, dict):
                if s.get("x-share") == "never":
                    return
                if s.get("type") == "string" and not {"pattern", "enum", "const"} & set(s):
                    free.append(at)
                if s.get("type") == "object" and s.get("additionalProperties") is not False:
                    open_objects.append(at)
                for k, v in s.items():
                    walk(v, at if k in ("properties", "items", "$defs") else f"{at}.{k}")
        walk(schema_check.load("pack.schema.json"), "$")
        self.assertEqual(sorted(free), sorted(["$.sources." + k for k in ("accession", "repository", "licence_text", "name")] + ["$.neighbours.compound_class", "$.series.ion_form.given_by_msdial.form"]
                                              + [f"$.occurrence.{k}.name" for k in [*guard.METADATA, "energies"]]))
        self.assertEqual(open_objects, ["$.limits"])

    def test_names_of_sources_ion_forms_and_classes(self):
        for change in (lambda p: p["sources"].append(dict(id="S9", kind="public_database", licence="open", name="house library")), lambda p: p["sources"].append(dict(id="S9", kind="public_database", licence="open")),
                       lambda p: p["sources"][0].update(name="lipid rules of MS-DIAL; the list of molecules comes from a private library")):
            self.refuse(change, word="sources")
        for t in ("[M+H]+", "[M+Na]+", "[M+CH3COO]-", "[M+H-2H2O]+", "[2M+H]+", "[M+TFA-H]-", "[M+IsoProp+H]+", "[M+2H]2+", "[M]+"):
            self.assertTrue(guard.ion_form(t), t)
        for t in ("[M+Secretamide]+", "[M+H]+ Secretamide", "[M secret]+", "M+H", "[M+H]", "[M+H]+\n", None):
            self.assertFalse(guard.ion_form(t), t)
        table = guard._class_names()
        for t in ("PC", "PE P-", "Cer ;O2", "AHexCer O- ;O3", "Ac3PIM2", "SM ;O3", "PE-Cer ;O3", "GM1 ;O2"):
            self.assertTrue(guard.class_name(t, table), t)
        for t in ("Secretamide A", "named: XY", "PC like Secretamide", "Phosphatidylsomething", "C16:0 thing"):
            self.assertFalse(guard.class_name(t, table), t)

    def test_a_file_that_hides_a_text_under_a_doubled_key_is_refused(self):
        w = self.world
        name = self.index[0]["pack_id"] + ".json"
        t = files.read_text(w / "out" / "shareable" / name)
        bad = w / "doubled.json"
        bad.write_text(t.replace('"form": "shareable",', '"form": "Secretamide A",\n "form": "shareable",', 1), encoding="utf-8", newline="\n")
        self.assertEqual(files.read_json(bad), files.read_json(w / "out" / "shareable" / name))
        code, said = quiet(guard.main, ["--studies", str(w / "out" / "studies.tsv"), "--", str(bad)])
        self.assertEqual(code, 2)
        self.assertIn("not written as", said)

    def test_a_study_whose_licence_changed_in_the_table_is_refused(self):
        studies = copy.deepcopy(self.studies)
        studies["INV-1"]["licence_text"] = "CC BY-NC-ND 4.0"
        self.assertTrue(guard.check(self.packs["shareable"], studies, licences.shareable(), self.forbidden))

    def test_every_local_only_key_of_the_schema_is_found(self):
        """The marks stand in the schema: one that the guard does not reach would be a hole."""
        found = []

        def walk(s, at):
            if isinstance(s, dict):
                if s.get("x-share") == "never":
                    found.append(at)
                for k, v in s.items():
                    walk(v, f"{at}.{k}")
            elif isinstance(s, list):
                for v in s:
                    walk(v, at)
        walk(schema_check.load("pack.schema.json"), "$")
        self.assertEqual(sorted(x.rsplit(".", 1)[1] for x in found), ["in_silico", "links", "names", "series_step"])

    def test_command_line(self):
        w = self.world / "out"
        name = self.index[0]["pack_id"] + ".json"
        base = ["--studies", str(w / "studies.tsv"), "--forbid", str(self.world / "private.txt"), "--"]
        self.assertEqual(quiet(guard.main, base + [str(w / "shareable" / name)])[0], 0)
        code, said = quiet(guard.main, base + [str(w / "shareable" / name), str(w / "shareable-nc-nd" / name)])
        self.assertEqual(code, 2)
        self.assertIn("REFUSED", said)
        self.assertEqual(quiet(guard.main, ["--allow-nc-nd"] + base + [str(w / "shareable-nc-nd" / name)])[0], 0)

    def test_a_refused_pack_is_not_written(self):
        w = self.world
        (w / "leaf.txt").write_text("leaf\n", encoding="utf-8")          # a word of the metadata that is also in a private list
        with mock.patch.object(pd, "read_parquet", from_pickle):
            code, said = quiet(build.main, self.args + ["--to", str(w / "out3"), "--forms", "shareable", "--forbid", str(w / "leaf.txt")])
        self.assertEqual(code, 2)
        self.assertEqual(list((w / "out3" / "shareable").iterdir()), [])
        self.assertIn("not written", said)


class Licences(unittest.TestCase):
    def test_classes(self):
        for repository, text, c in (("a", "CC0 1.0", "open"), ("a", "CC BY 4.0", "open"), ("a", "CC BY-NC-ND", "nc_nd"), ("a", "CC BY-NC 4.0", "nc_nd"), ("a", "CC-BY-ND-4.0", "nc_nd"), ("a", "CC BY-SA 4.0", "unknown"),
                                    ("metabolights", "EMBL-EBI Terms of Use", "terms"), ("metabobank", "", "citation"), ("a", "", "unknown"), ("a", "all rights reserved", "unknown")):
            self.assertEqual(licences.licence_class(repository, text), c, text)

    def test_the_strictest_counts(self):
        self.assertEqual(licences.strictest(["open", "nc_nd", "terms"]), "nc_nd")
        self.assertEqual(licences.strictest([]), "private")

    def test_unknown_licences_cannot_be_allowed(self):
        with self.assertRaises(ValueError):
            licences.shareable(("open", "unknown"))
        with self.assertRaises(ValueError):
            build.read_form("shareable:everything")


class Parts(unittest.TestCase):
    def test_formulas(self):
        f = [x["formula"] for x in chem.formulas(184.07332, 0.0015, "ion", 1)]
        self.assertIn("C5H15NO4P", f)
        self.assertEqual(f, sorted(f))
        self.assertIn("H4O2", [x["formula"] for x in chem.formulas(chem.mass("H4O2"), 0.001, "loss", 1)])          # two molecules of water
        self.assertFalse([x for x in chem.formulas(500.3, 0.01, "ion", 1) if "Cl" in x["formula"]])

    def test_forms_with_one_difference_stand_together(self):
        for d, pairs in chem.form_differences(1):
            for a, b in pairs:
                (_, x, _), (_, y, _) = chem.read_adduct(a), chem.read_adduct(b)
                self.assertAlmostEqual(x - y, d, delta=0.01)

    def test_data_independent_spectra_are_left_out_when_others_are_there(self):
        row = lambda dia, extra: dict(mz=[100.0, 200.0, 300.0 + extra], it=[1.0, 2.0, 3.0], precursor=500.0, cls="Orbitrap", study="a", dia=dia)  # noqa: E731
        c = spectra.consensus([row(False, 0), row(False, 0), row(True, 50), row(True, 50), row(True, 50)])
        self.assertEqual((c["spectra_used"], c["acquisition"], [round(i["mz"]) for i in c["ions"]]), (2, "data dependent", [100, 200, 300]))
        self.assertEqual(spectra.consensus([row(False, 0), row(True, 50), row(True, 50)])["spectra_used"], 3)

    def test_one_vote_per_spectrum(self):
        m = np.array([100.0, 100.0005, 100.001, 250.0])
        g = spectra.merge(m, np.array([1.0, 0.5, 0.8, 1.0]), np.array([0, 0, 1, 1]), np.full(4, 0.002), 2)
        self.assertEqual([sorted(x.tolist()) for x in g], [[0, 2]])

    def test_retention_needs_enough_members(self):
        self.assertIsNone(evidence.fit([0, 1, 2], [0, 0, 0], [1, 2, 3]))
        self.assertIsNone(evidence.fit([1, 1, 1, 1], [0, 1, 2, 3], [1, 2, 3, 4]))
        self.assertTrue(np.isnan(evidence.fit([0, 1, 2, 3], [0, 0, 0, 0], [1, 2, 3, 4])["per_double_bond"]))

    def test_relations_between_two_series(self):
        d = chem.form_mass("NH4") - chem.form_mass("H")
        a = [dict(run=0, study="a", member="s1m%d" % i, rt=i, mz=500 + 14.01565 * i + d, accuracy="Orbitrap") for i in range(4)]
        b = [dict(run=0, study="a", member="s2m%d" % i, rt=i + 0.01, mz=500 + 14.01565 * i, accuracy="Orbitrap") for i in range(4)]
        r = evidence.relations({"s1": (1, a), "s2": (1, b)})
        self.assertEqual((len(r), r[0]["members"], r[0]["forms"]), (1, 4, [["[M+NH4]+", "[M+H]+"]]))
        self.assertEqual(evidence.relations({"s1": (1, a), "s2": (1, [dict(x, rt=x["rt"] + 0.3) for x in b])}), [])

    def test_no_formula_of_the_precursor_anywhere(self):
        s = json.dumps(schema_check.load("pack.schema.json")["$defs"]["member"])
        self.assertNotIn("formula", s)

    def test_the_checker_refuses_schemas_it_does_not_know(self):
        with self.assertRaises(ValueError):
            schema_check.errors(1, {"multipleOf": 2})
        self.assertTrue(schema_check.errors(True, {"type": "number"}))
        self.assertTrue(schema_check.errors(float("nan"), {"type": "number"}))


def stub_proposer(pack_text, answer):
    """Stands in for a proposer: returns a prepared answer for the pack, whatever the pack says."""
    p = json.loads(pack_text)
    return dict(copy.deepcopy(answer), schema="lipid-class-proposal/2", pack_id=p["pack_id"], pack_checksum=pack.checksum(pack_text), proposer=dict(kind="program", name="stub", version="1"))


def right_answer(p):
    s = p["series"][0]
    tracks = {t: x["id"] for x in s["one_chain"] for t in [y["type"] for y in x["chain_types"]]}
    first = s["members"][0]
    return dict(outcome="proposal", proposal=dict(
        level="L3-SC", class_name="invented diacyl class",
        chains=[dict(id="R1", type="acyl", carbons=[14, 18], double_bonds=[0, 1]), dict(id="R2", type="acyl", carbons=[14, 18], double_bonds=[0, 1])],
        structure=dict(blocks=[dict(name="head", fixed={"C": 8, "H": 19, "N": 1, "O": 9, "S": 1}, chains=[]), dict(name="two acyl groups for two H", fixed={"H": -2, "O": 2}, chains=["R1", "R2"])], bonds="two esters"),
        sum_formula=dict(fixed=FIXED, chains=["R1", "R2"]),
        series=[dict(series="s1", ion_form="[M-H]-", member=first["id"], carbons=30, double_bonds=0)],
        diagnostic=[dict(id="D1", series="s1", kind="ion", fixed=HEAD, chains=[], origin="head group", pack_items=[s["constant"][0]["id"]]),
                    dict(id="D2", series="s1", kind="loss", fixed=LOSS, chains=[], origin="part of the head group", pack_items=[s["whole"][0]["id"]])],
        chain_ions=[dict(id="F1", series="s1", kind="ion", fixed={"H": -1, "O": 2}, chains=["R1"], origin="carboxylate", pack_items=[tracks["carboxylate"]])],
        absent=[dict(id="N1", series="s1", kind="ion", fixed={"H": 2, "O": 4, "P": 0}, chains=[], origin="another head group")],
        nearest_known_class=dict(name="none", more={}, less={}, difference="invented"), alternatives=[],
        confidence=dict(grade="low", statement="prepared for a test", open_points=[])))


class Proposal(World):
    def setUp(self):
        self.text = files.read_text(self.world / "out" / "local" / (self.index[0]["pack_id"] + ".json"))
        self.pack = json.loads(self.text)

    def wrong(self, change, word):
        a = right_answer(self.pack)
        change(a["proposal"])
        bad = proposal.check(stub_proposer(self.text, a), self.pack, pack.checksum(self.text))
        self.assertTrue(any(word in x for x in bad), bad)

    def test_a_right_answer_has_the_right_form(self):
        self.assertEqual(proposal.check(stub_proposer(self.text, right_answer(self.pack)), self.pack, pack.checksum(self.text)), [])

    def test_an_abstention_needs_a_reason(self):
        a = stub_proposer(self.text, dict(outcome="abstention", abstention=dict(reason="ion form not settled", explanation="no partner ion")))
        self.assertEqual(proposal.check(a, self.pack), [])
        del a["abstention"]
        self.assertTrue(proposal.check(a, self.pack))
        self.assertTrue(proposal.check(stub_proposer(self.text, dict(outcome="abstention", abstention=dict(reason="do not know", explanation="x"))), self.pack))

    def test_wrong_forms(self):
        self.wrong(lambda p: p["diagnostic"].pop(), "fewer than two different ions")
        self.wrong(lambda p: p["diagnostic"].clear(), "0 items")
        self.wrong(lambda p: p["diagnostic"].__setitem__(1, dict(p["diagnostic"][0], id="D2")), "fewer than two different")
        self.wrong(lambda p: p["diagnostic"][1].update(fixed={"H": 2, "O": 1}), "fewer than two different")          # water says nothing
        self.wrong(lambda p: p["diagnostic"][0].update(pack_items=["K99"]), "tracks that the pack does not hold")
        self.wrong(lambda p: p["diagnostic"][0].update(chains=["R3"]), "not described")
        self.wrong(lambda p: p["diagnostic"][0].update(series="s4"), "not in the pack")
        self.wrong(lambda p: p["sum_formula"].update(chains=["R1"]), "every chain once")
        self.wrong(lambda p: p["sum_formula"].update(fixed=dict(FIXED, H=-99)), "negative")
        self.wrong(lambda p: p["structure"]["blocks"][0].update(fixed={"C": 1}), "add up")
        self.wrong(lambda p: p["series"][0].update(ion_form="[M+H]+"), "wrong charge")
        self.wrong(lambda p: p.update(level="L1"), "none of")
        self.wrong(lambda p: p.update(remark="x"), "not part of the format")

    def test_an_ether_needs_an_ion_of_its_chain(self):
        def ether(p):
            p["chains"][1]["type"] = "alkyl"
        self.wrong(ether, "ether chain without an ion")

        def with_ion(p):
            ether(p)
            p["chain_ions"].append(dict(p["chain_ions"][0], id="F2", chains=["R2"]))
        a = right_answer(self.pack)
        with_ion(a["proposal"])
        self.assertEqual(proposal.check(stub_proposer(self.text, a), self.pack), [])

    def test_another_pack_is_noticed(self):
        a = stub_proposer(self.text, right_answer(self.pack))
        self.assertTrue(proposal.check(dict(a, pack_id="P" + "0" * 12), self.pack))
        self.assertTrue(proposal.check(a, self.pack, "0" * 64))

    def test_the_formula_of_the_smiles(self):
        """Phosphatidylcholine from the textbook, only to test the notation."""
        if proposal.formula_of_smiles("C") is None:
            self.skipTest("RDKit is not here")

        def smiles(text, fixed):
            def f(p):
                p["structure"] = dict(smiles=text)
                p["sum_formula"]["fixed"] = fixed
                p["diagnostic"][0]["fixed"] = {"C": 4, "H": 11, "N": 1, "O": 4, "P": 1}
            return f
        fixed = {"C": 8, "H": 16, "N": 1, "O": 8, "P": 1}
        good = right_answer(self.pack)
        smiles("C[N+](C)(C)CCOP([O-])(=O)OCC(CO{R1})O{R2}", fixed)(good["proposal"])
        self.assertEqual(proposal.check(stub_proposer(self.text, good), self.pack), [])
        self.wrong(smiles("C[N+](C)(C)CCOP([O-])(=O)OCC(CO{R1})O{R2}", dict(fixed, H=18)), "not the sum formula")
        self.wrong(smiles("C[N+](C)(C)CCOP([O-])(=O)OCC(CO{R1})O", fixed), "every chain once")
        self.wrong(smiles("C[N+](C)(C)CCOP(((O{R1})O{R2}", fixed), "cannot be read")

    def test_command_line(self):
        a = self.world / "answer.json"
        a.write_text(json.dumps(stub_proposer(self.text, right_answer(self.pack))), encoding="utf-8")
        f = str(self.world / "out" / "local" / (self.pack["pack_id"] + ".json"))
        self.assertEqual(quiet(proposal.main, ["--pack", f, str(a)])[0], 0)
        a.write_text("{}", encoding="utf-8")
        self.assertEqual(quiet(proposal.main, ["--pack", f, str(a)])[0], 2)


class Page(World):
    def test_one_section_per_family_and_nothing_from_outside(self):
        w = self.world
        i = self.index[0]["pack_id"]
        (w / "notes.tsv").write_text(f"pack_id\tgroup\theading\tnote\n{i}\t試験\t架空のファミリー\t<b>注</b>\nP000000000000\t試験\tない\t\n", encoding="utf-8")
        code, said = quiet(page.main, ["--packs", str(w / "out" / "local"), "--notes", str(w / "notes.tsv"), "--to", str(w / "page.html"), "--title", "試験"])
        t = files.read_text(w / "page.html")
        self.assertEqual(code, 0)
        self.assertIn("no pack for", said)
        self.assertEqual(t.count("<section"), 1)
        self.assertIn("&lt;b&gt;", t)          # notes are text, not markup
        for word in ("http:", "https:", "<script", "<link", "url(", "@import"):
            self.assertNotIn(word, t)
        for word in ("Arial", "保持時間", "動かないイオン", "ブランク", "出現"):
            self.assertIn(word, t)
        self.assertEqual(t.count("<svg"), t.count("</svg>"))

    def test_members_are_spread_over_the_masses(self):
        m = [dict(precursor_mz=500.0 + i, ms2=dict(spectra_used=1)) for i in range(30)]
        c = page.chosen(m)
        self.assertEqual(len(c), page.SHOWN_MEMBERS)
        self.assertEqual(c, sorted(c, key=lambda x: x["precursor_mz"]))


class NoService(unittest.TestCase):
    def test_no_program_of_the_tool_can_reach_a_service(self):
        words = ("import socket", "import http", "urllib", "requests", "httpx", "aiohttp", "subprocess", "anthropic", "openai", "api_key")
        for f in sorted((TOOLS / "lipid_proposal").glob("*.py")):
            t = f.read_text(encoding="utf-8").lower()
            found = {w for w in words if w in t}
            # propose.py alone starts `claude`; it names "anthropic" to keep such variables away from it, and to find the program
            self.assertEqual(found, {"subprocess", "anthropic"} if f.name == "propose.py" else set(), f.name)

    def test_only_the_proposer_is_imported_by_nobody(self):
        for f in sorted((TOOLS / "lipid_proposal").glob("*.py")):
            self.assertNotRegex(f.read_text(encoding="utf-8"), r"import [^\n]*\bpropose\b", f.name)


if __name__ == "__main__":
    unittest.main()
