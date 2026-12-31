"""The proposer of tools/lipid_proposal: the text of a pack, what may be sent, the call, the budget, and the proposer without a model.
On invented data, with an invented program in the place of `claude`. Nothing leaves the machine."""
import copy
import json
from pathlib import Path
import re
import sys
import unittest
from unittest import mock

try:
    import numpy  # noqa: F401
    import pandas  # noqa: F401
    import rdkit  # noqa: F401
except ImportError:
    raise unittest.SkipTest("numpy, pandas and RDKit are needed for tools/lipid_proposal")

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "tools"), str(HERE)]
try:
    import test_lipid_proposal as base
    import test_lipid_proposal_verify as checked
    from lipid_proposal import baseline, chem, files, pack, pack_text, proposal, propose, verify
finally:
    del sys.path[:2]

MODEL = "model-of-a-test"
# stands in for the program: writes down what it was given, then says what say.json tells it to
FAKE = '''
import json, os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
say = json.load(open(os.path.join(here, "say.json"), encoding="utf-8"))
a = sys.argv[1:]
with open(os.path.join(here, "seen-%020d-%d.json" % (time.time_ns(), os.getpid())), "w", encoding="utf-8") as h:           # a file for each call: several run at once
    h.write(json.dumps(dict(args=a, env=sorted(os.environ), cwd=os.listdir("."), folder=os.getcwd(), message=sys.stdin.read(), prompt=open(a[a.index("--system-prompt-file") + 1], encoding="utf-8").read())))
model = say.get("model", a[a.index("--model") + 1])
out = [dict(dict(type="system", subtype="init", tools=[], mcp_servers=[], skills=[], slash_commands=[], model=model, apiKeySource="none", claude_code_version="0"), **say.get("init", {})),
       dict(type="rate_limit_event", rate_limit_info=dict(status=say.get("status", "allowed"), rateLimitType="seven_day", utilization=0.25)),
       dict(type="assistant", message=dict(model=model, content=[dict(type="text", text=say["answer"])])),
       dict(type="result", is_error=say.get("status") == "rejected", num_turns=1, stop_reason="end_turn", result=say["answer"], total_cost_usd=0.5, modelUsage={model: {}},
            usage=dict(input_tokens=2, cache_creation_input_tokens=100, cache_read_input_tokens=30, output_tokens=40, output_tokens_details=dict(thinking_tokens=10)))]
print("\\n".join(json.dumps(x) for x in out))
'''


def short(p):
    """The right answer in the short form that a model writes."""
    x = copy.deepcopy(p["proposal"])
    del x["sum_formula"]
    for k in ("diagnostic", "chain_ions", "absent"):
        for i in x[k]:
            del i["id"]
    x["diagnostic"][0]["fixed"] = chem.write_formula(x["diagnostic"][0]["fixed"])           # a formula as text is read too
    return dict(outcome="proposal", proposal=x)


class Proposer(checked.Verified):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.folder = cls.world / "out" / "shareable-nc-nd"
        cls.file = next(cls.folder.glob("*.json")) if cls.folder.is_dir() else next(p for p in (cls.world / "out").glob("*/*.json") if files.read_json(p).get("policy") == propose.POLICY.written() and files.read_json(p)["form"] == "shareable")
        cls.sent = files.read_json(cls.file)
        cls.good = checked.answers.right(cls.sent, pack.checksum(files.read_text(cls.file)), cls.truth, cls.background)

    def setUp(self):
        self.here = self.world / self.id().rsplit(".", 1)[1]
        self.here.mkdir()
        (self.here / "claude.py").write_text(FAKE, encoding="utf-8")
        (self.here / "prompt.v9.md").write_text("an invented prompt", encoding="utf-8")
        self.say(json.dumps(short(self.good)))

    def say(self, answer, **more):
        (self.here / "say.json").write_text(json.dumps(dict(more, answer=answer)), encoding="utf-8")

    def seen(self):
        return [json.loads(f.read_text(encoding="utf-8")) for f in sorted(self.here.glob("seen-*.json"))]

    def run_it(self, *more, packs=None, most=10):
        a = ["--packs", *map(str, packs or [self.file]), "--studies", str(self.world / "out" / "studies.tsv"), "--forbid", str(self.world / "private.txt"), "--prompt", str(self.here / "prompt.v9.md"), "--model", MODEL,
             "--ledger", str(self.here / "calls.tsv"), "--most-calls", str(most), "--claude", str(self.here / "claude.py"), "--out", str(self.here / "out"), *(() if "--set" in more else ("--no-set",)), *more]
        return base.quiet(propose.main, a)


class Text(Proposer):
    def test_every_fact_is_in_the_text(self):
        def leaves(x, at=()):
            for k, v in x.items() if isinstance(x, dict) else enumerate(x):
                if isinstance(v, (dict, list)):
                    yield from leaves(v, at + (k,))
                else:
                    yield at + (k,), v
        p = copy.deepcopy(self.sent)
        text, n = pack_text.lay(p), 0
        for at, v in list(leaves(p)):
            if at in (("schema",), ("form",)) or at[-1] == "licence" and at[0] != "sources":
                continue                    # the text says why these are left out
            x = p
            for k in at[:-1]:
                x = x[k]
            x[at[-1]] = not v if isinstance(v, bool) else -v if at[-1] == "polarity" else v + 1 if isinstance(v, (int, float)) else 0.37 if v is None else v + "9"
            try:
                self.assertNotEqual(pack_text.lay(p), text, at)
            except ValueError:
                pass                        # refused: not left out in silence either
            x[at[-1]] = v
            n += 1
        self.assertGreater(n, 300)
        self.assertLess(len(text), 0.4 * len(files.json_text(p)))

    def test_an_unknown_part_and_another_form_are_refused(self):
        for change in (lambda p: p.update(neighbours=[]), lambda p: p["series"][0].update(rule_names=["x"]), lambda p: p["series"][0]["members"][0].update(links=["x"]), lambda p: p["series"][0]["members"][0]["ms2"]["ions"][0].update(name="x")):
            p = copy.deepcopy(self.sent)
            change(p)
            with self.assertRaises(ValueError):
                pack_text.lay(p)
        with self.assertRaises(ValueError):
            pack_text.lay(self.pack)


class MayBeSent(Proposer):
    def test_only_the_form_for_a_model_is_sent(self):
        others = [p for p in (self.world / "out").glob("*/*.json") if p.parent != self.file.parent]
        self.assertEqual(len(others), 3)
        for p in others:
            code, said = self.run_it(packs=[self.file, p])
            self.assertEqual(code, 2)
            self.assertIn("REFUSED", said)
        self.assertEqual(self.seen(), [])
        self.assertFalse((self.here / "calls.tsv").exists())

    def test_a_changed_pack_is_refused(self):
        def word(p):
            p["occurrence"]["organisms"].append(dict(p["occurrence"]["organisms"][0], name="Secretamide A"))
        for n, (change, write) in enumerate(((word, files.json_text), (lambda p: None, json.dumps), (lambda p: p["sources"][0].update(licence="open", accession="NOT-THERE"), files.json_text))):
            p = copy.deepcopy(self.sent)
            change(p)
            f = self.here / f"{n}.json"
            files.write_text(write(p), str(f))
            code, said = self.run_it(packs=[f])
            self.assertEqual(code, 2, n)
            self.assertNotIn("Secretamide", said)
        self.assertEqual(self.seen(), [])

    def test_the_locked_part_is_refused_by_folder_and_by_id(self):
        top = self.here / "set"
        inside = top / "locked" / "shareable-nc-nd" / self.file.name
        inside.parent.mkdir(parents=True)
        files.write_text(files.read_text(self.file), str(inside))
        renamed = self.here / "other.json"
        files.write_text(files.read_text(self.file), str(renamed))
        for p, more in ((inside, []), (inside, ["--set", str(top)]), (self.file, ["--set", str(top)]), (renamed, ["--set", str(top)]), (inside, ["--set", str(top), "--locked"]), (inside, ["--locked"])):
            code, said = self.run_it(*more, packs=[p])
            self.assertEqual(code, 2, (p, more))
            self.assertIn("locked", said)
        with mock.patch.object(sys, "stderr"), self.assertRaises(SystemExit):          # a copy of a locked pack elsewhere would not be noticed: the set must be named
            propose.main(["--packs", str(renamed), "--studies", "s", "--ledger", "l", "--most-calls", "1", "--out", "o"])
        self.assertEqual(self.seen(), [])
        files.write_text(files.json_text(dict(run="test")), str(top / "opened.json"))
        self.assertEqual(self.run_it("--set", str(top), packs=[inside])[0], 2)                # opened, but not asked for
        self.assertEqual(self.run_it("--set", str(top), "--locked", packs=[inside])[0], 0)
        self.assertEqual(len(self.seen()), 1)


class Call(Proposer):
    def test_the_call_is_isolated_and_written_down(self):
        with mock.patch.dict("os.environ", {"ANTHROPIC_API_KEY": "x", "ANTHROPIC_BASE_URL": "x", "CLAUDE_CODE_SOMETHING": "x", "MCP_SOMETHING": "x"}):
            code, said = self.run_it()
        self.assertEqual(code, 0, said)
        s, = self.seen()
        self.assertFalse([k for k in s["env"] if k.upper().startswith(("ANTHROPIC", "CLAUDE", "MCP_"))])
        self.assertEqual(s["cwd"], [])
        self.assertFalse(Path(s["folder"]).exists())
        self.assertEqual(s["prompt"], "an invented prompt")
        self.assertIn(pack_text.lay(self.sent), s["message"])
        a = s["args"]
        self.assertEqual((a[a.index("--tools") + 1], a[a.index("--setting-sources") + 1], a[a.index("--model") + 1], a[a.index("--effort") + 1]), ("", "", MODEL, "high"))
        for k in ("-p", "--strict-mcp-config", "--safe-mode", "--disable-slash-commands", "--no-session-persistence"):
            self.assertIn(k, a)
        self.assertNotIn("--mcp-config", a)
        name = f"{self.sent['pack_id']}.1.json"
        r = files.read_json(self.here / "out" / "calls" / name)
        self.assertEqual((r["models"], r["input_tokens"], r["output_tokens"], r["thinking_tokens"], r["week_used"]), ([MODEL], 132, 40, 10, 0.25))
        self.assertEqual(r["pack_sha256"], pack.checksum(files.read_text(self.file)))
        self.assertEqual(r["prompt_sha256"], pack.checksum("an invented prompt"))
        text = files.read_text(self.here / "out" / "answers" / name)
        p = json.loads(text)
        self.assertEqual(r["form_errors"], [])
        self.assertEqual(p["proposer"], dict(kind="language model", name=MODEL, version="prompt.v9"))
        v = verify.verify(p, self.sent, r["pack_sha256"], self.classes, self.background)
        self.assertEqual(v["verdict"], "pass", v)
        self.assertEqual(self.run_it()[0], 0)                       # what is there is not asked for again
        self.assertEqual(len(self.seen()), 1)
        self.assertEqual(files.read_tsv(self.here / "out" / "runs.tsv")[0]["input_tokens"], "132")

    def test_a_wrong_composition_is_set_by_arithmetic_and_noted(self):
        x = short(self.good)
        x["proposal"]["series"][0]["carbons"] += 2
        self.say(json.dumps(x))
        self.run_it()
        name = f"{self.sent['pack_id']}.1.json"
        self.assertEqual(files.read_json(self.here / "out" / "answers" / name)["proposal"]["series"], self.good["proposal"]["series"])
        self.assertIn("set by arithmetic", files.read_json(self.here / "out" / "calls" / name)["notes"][0])

    def test_abstention_and_unreadable_answers(self):
        self.say('Here it is: {"outcome": "abstention", "abstention": {"reason": "not a lipid", "explanation": "write to a.b@example.org", "would_help": []}}')
        self.assertEqual(self.run_it()[0], 0)
        name = f"{self.sent['pack_id']}.1.json"
        p = files.read_json(self.here / "out" / "answers" / name)
        self.assertEqual(proposal.check(p, self.sent, pack.checksum(files.read_text(self.file))), [])
        self.assertNotIn("example.org", (self.here / "out" / "calls" / name).read_text(encoding="utf-8"))
        for n, text in ((2, "I cannot say."), (3, '{"outcome": "proposal", "proposal": 5}'), (4, '{"outcome": "proposal", "proposal": {"chains": 3, "structure": "x"}}'), (5, '{"outcome": ')):
            self.say(text)
            self.assertEqual(self.run_it("--first", str(n))[0], 0)
            self.assertEqual(files.read_tsv(self.here / "calls.tsv")[-1]["form"], "wrong")

    def test_a_call_that_sees_more_is_thrown_away_and_ends_the_run(self):
        for n, more in enumerate((dict(init=dict(tools=["Read"])), dict(init=dict(mcp_servers=[dict(name="x")])), dict(init=dict(skills=["x"])), dict(init=dict(apiKeySource="ANTHROPIC_API_KEY")), dict(model="another-model")), 1):
            self.say("{}", **more)
            code, said = self.run_it("--first", str(n), "--repeats", "3", "--at-once", "1")
            self.assertEqual(code, 2)
            self.assertIn("not isolated", said)
            self.assertEqual(len(self.seen()), n)
        self.assertEqual(list((self.here / "out" / "answers").iterdir()), [])

    def test_the_limit_of_the_plan_ends_the_run(self):
        self.say("limit reached", status="rejected")
        code, said = self.run_it("--repeats", "5", "--at-once", "1")
        self.assertEqual(code, 3, said)
        self.assertEqual(len(self.seen()), 1)
        self.assertEqual(list((self.here / "out" / "answers").iterdir()), [])

    def test_the_budget_holds_over_all_runs(self):
        self.run_it("--repeats", "2", most=3)
        code, said = self.run_it("--first", "3", "--repeats", "4", most=3)
        self.assertEqual(code, 2)
        self.assertIn("budget", said)
        self.assertEqual(len(self.seen()), 3)
        self.assertEqual(len(files.read_tsv(self.here / "calls.tsv")), 3)


class Prompts(unittest.TestCase):
    def test_the_example_of_every_prompt_has_the_right_form(self):
        folder = HERE.parent / "tools" / "lipid_proposal" / "prompts"
        # tartrate with both chains 16:0, [M-H]-
        mz = chem.mass_of(proposal.add(chem.read_formula("C7H8O10"), proposal.chain_unit(16, 0), proposal.chain_unit(16, 0), {"H": -1})) + chem.ELECTRON
        self.assertTrue(list(folder.glob("*.md")))
        self.assertEqual(len({f.read_text(encoding="utf-8") for f in folder.glob("*.md")}), len(list(folder.glob("*.md"))))
        for f in sorted(folder.glob("*.md")):
            t = f.read_text(encoding="utf-8")
            x = propose.read_answer(t[t.index("Example of the form"):])
            s = dict(id="s1", polarity=-1, members=[dict(id="s1m1", c=0, db=0, precursor_mz=mz, accuracy="Orbitrap")], constant=[dict(id="K1")], whole=[dict(id="W1")], one_chain=[dict(id="C1")])
            p, notes = propose.complete(x, dict(pack_id="P" + "a" * 12, series=[s]), "0" * 64, "m", f.stem)
            self.assertEqual(notes, [], f.name)
            self.assertEqual(p["proposal"]["sum_formula"]["fixed"], chem.read_formula("C7H8O10"), f.name)
            self.assertFalse(re.search(r"\b(MTBKS|MTBLS|ST00|MPST|PR00)\d*", t), f.name)


class Baseline(Proposer):
    def test_it_names_a_class_of_its_table_and_nothing_else(self):
        text = files.read_text(self.file)
        table = verify.Classes()
        q = baseline.propose(self.sent, pack.checksum(text), table)
        v = verify.verify(q, self.sent, pack.checksum(text), self.classes, self.background)
        self.assertFalse(v["verdict"] == "pass", q)                 # the invented class is not in the table
        own = self.here / "classes.tsv"
        own.write_text("name\tgroup\tchains\tin_msdial\tsmiles\ninvented\tx\tacyl,acyl\tno\t" + checked.SMILES + "\n", encoding="utf-8")
        q = baseline.propose(self.sent, pack.checksum(text), verify.Classes(str(own)))
        self.assertEqual((q["outcome"], q["proposal"]["class_name"]), ("proposal", "invented"))
        self.assertEqual(q["proposal"]["series"][0]["carbons"], 30)


if __name__ == "__main__":
    unittest.main()
