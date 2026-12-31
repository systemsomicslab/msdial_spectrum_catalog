# Evidence packs and class proposals for unknown lipid families

`tools/lipid_proposal` collects what is known about one family of unnamed spectra that differ by CH2 and H2, and defines the form in which a class may be proposed for it.

    family -> evidence pack -> proposal -> check of the form -> verification by a program -> reading by a person

One program, `propose.py`, asks a language model for the proposal (see "The proposer"). It is the only one that reaches a service, no other program of the tool uses it, and a test checks both. What may be given to a model is a decision of the author: public spectra, packs of studies with a no-derivatives licence included, but nothing from a private library and no names given by lipid rules.

Everything needs numpy and pandas; the build also needs pyarrow; the verifier and all that follows need RDKit. The check of the form works without RDKit: the check of SMILES is then skipped and the program says so. The core in `src/` does not import any of it.

## Words

| word | meaning |
| --- | --- |
| series | nodes whose precursors differ by n x CH2 + k x H2 and whose MS/MS agree (`tools/lipid_series`) |
| family | one or more series that belong to the same compounds, for example two ion forms |
| member | one composition of a series: `c` carbon atoms and `db` double bonds more than the lightest one. The absolute numbers are not known |
| pack | everything about one family, one JSON file, `lipid-evidence-pack/2` (`pack.schema.json`) |
| proposal | a class with rules that can be tested, or an abstention, `lipid-class-proposal/2` (`proposal.schema.json`) |

A change of a format gets a new number. The checker reads only the keywords of JSON schema that the two files use and refuses any other.

## The evidence pack

| part | what it holds | how it is made |
| --- | --- | --- |
| members | precursor m/z, retention time, M+1 and M+2, signs of a charge above one, blank, number of spectra and studies | median over the spectra of the member |
| `ms2` | fragments seen in at least half of the spectra, with the range of m/z and intensity over the studies | one vote per spectrum. From two data dependent spectra on, data independent ones are left out, because their fragments can come from other precursors |
| `constant` (K) | ions with the same m/z in at least 60 % of the members | with every formula candidate |
| `whole` (W) | ions that move with the whole lipid, so their loss is constant | with every formula candidate and a mark for common small losses |
| `one_chain` (C) | ions that move, but not with the whole lipid | see below, with the number of such tracks at displaced lattices |
| `chain_ions` | ions whose mass or loss fits a fatty chain (C12 to C26, sphingoid bases) | every candidate, with the share at displaced masses |
| `ion_form` | partner ions: same run, same time, same height profile, mass difference of two ion forms | the difference and all pairs of forms that have it, with the count at displaced differences. The form that MS-DIAL wrote is listed apart: it writes [M+H]+ or [M-H]- also when nothing is known |
| `ms2_masses` | whether the fragment masses of the series are right: `reliable`, `shifted` or `not measured`, with the median, lowest and highest error of its runs | `run_errors.py`, see below. The masses in the pack are not corrected |
| `two_below` | per member, how many spectra have a precursor that looks like the M+2 peak of another ion | same run, same time, same height profile, an ion 2.0067 (two 13C) below that is at least twice as tall. H2 is 2.0157 |
| `retention` | RT = a + b x carbon + d x double bond, run by run | median, lowest and highest value; the points of one run as an example. No HILIC |
| `relations` | two series of the family that elute together at one mass difference | all pairs of ion forms with this difference |
| `neighbours` | named spectra that agree by rule B of `tools/ms2_neighbours`, by class | "same class or shared substructure", or "grouping only". Pairs of two different known adducts are left out |
| `in_silico` | names from computed spectra | weak evidence, local form only |
| `occurrence` | organisms, sample types, separation, makers, collision energies, counted in studies | public metadata |
| `series_step` | rank, band, false share of the band, nearest class | from `tools/lipid_series`, local form only |
| `links` | run and alignment ID | local form only |
| `sources`, `from`, `licence` | where every item came from, and the strictest licence class of these sources | |

Three rules hold for all parts:

- **No formula of a precursor.** Fragment rules never use it as evidence, so the pack does not hold one. Formula candidates of fragments come from the mass alone.
- **All candidates, none chosen.** They are sorted by formula, not by error. The tolerance and the count are given.
- **Constant is an observation, not a claim about a head group.** A chain that all members share is constant too. Chain candidates are therefore listed for constant ions as well.

### Limits

All limits stand in `limits.py` and are written into each pack. The larger of the two values holds.

| | Orbitrap | time of flight and other |
| --- | --- | --- |
| same fragment in several spectra | 2 mDa or 12 ppm | 5 mDa or 25 ppm |
| same fragment in several members | 2 mDa or 8 ppm | 5 mDa or 20 ppm |
| same loss in several members (ppm of the precursor) | 2 mDa or 5 ppm | 5 mDa or 10 ppm |
| formula or chain of an ion | 1.5 mDa or 7 ppm | 4 mDa or 15 ppm |
| formula or chain of a loss (ppm of the precursor) | 2 mDa or 3.5 ppm | 4 mDa or 7 ppm |

They were set on fragments with a known formula in spectra of known lipids, before any unknown family was built. Elements of the candidates: C, H, N 0-6, O 0-20, P 0-3, S 0-2, Na 0-1, Cl 0-1 (no Cl in positive ions).

### Ions that move with one chain

Ions from 5 % of the strongest fragment are joined when they differ by at most 2 x CH2 and 4 x H2. The most common position is the hub. A position stays when its mass fits the hub on the lattice. The track counts when 60 % of the members have an ion on it, and a third of the members (at least three) have one outside the hub.

The hub and the third were added after a test on series of known classes. A chain of small steps alone gave many tracks also at displaced lattices, because one chance link is enough to join two ions. The number at displaced lattices stands beside every series, so that a reader sees how much a track is worth.

### Runs whose MS/MS masses are off

`run_errors.py` measures the error of each run on ions of known formula in the spectra of known lipids of the same run (at least 5 ions). Out come numbers only: the median error and the spread. A run is off when one of the two is above the limit of a formula (7 ppm Orbitrap, 15 ppm others). A member is off when at least half of its spectra from measured runs come from such runs.

- `shifted`: more than 40 % of the members are off. An ion can then miss the 60 % of the members that it needs.
- `reliable`: at least 60 % of the members come mostly from measured runs and are not off.
- `not measured`: everything else, also every pack that is built without `--run-errors`.

The verifier uses this statement. It is a computed value, so it may stand in both forms of a pack. It says nothing about a run without known lipids.

## Two forms

- **local**: everything. It stays on the machine of the laboratory.
- **shareable**: only spectra of public studies whose licence class is allowed, and values computed from them. It is **computed again from the allowed spectra**; nothing is cut out of the local pack. When no series keeps four compositions with two carbon numbers, there is no shareable pack, and the reason is written into `index.tsv`.

| licence class | what | shareable |
| --- | --- | --- |
| `open` | CC0, CC BY | yes |
| `citation` | repository without a licence per study that asks for a citation | yes |
| `terms` | terms of use of the repository | yes |
| `nc_nd` | any licence with NC or ND | only with `:nc_nd` |
| `unknown` | no licence found, or one the program does not know | never |
| `private` | private library and everything that rests on it | never |

The classes order how strict a licence is. They are no legal advice. Whether a consensus spectrum of studies under a no-derivatives licence may be passed on at all is a question for the author, so the switch is off unless it is given.

Two more switches are off for the same reason (the error of the MS/MS masses in `ms2_masses` is not one of them: it changes no mass, and no name can be read from it):

- `:rule_names` lets class names in that the lipid rules of MS-DIAL gave. The rules are public code. But the list of molecules that a run used can be a laboratory library, and then a name rests on it. The guard cannot know which list was used.
- `:run_shift` lets the mass shift of a run be used. It is computed from named compounds, also from private libraries. Without it the precursors keep the error of the run. The limits for fragments do not depend on it.

### What the guard asks

`guard.py` does not trust the pack:

1. Every key must be part of the format. Keys marked `x-share` in the schema are refused unless their switch is given.
2. The policy in the pack must not be wider than the one on the command line.
3. The licence class of every source is worked out again from the table of studies.
4. Every item must name its sources, and its licence must be the strictest of them.
5. Every free word must stand in the public metadata of these studies. All other texts have a fixed form: ids, ion forms made of short groups with a mass, class names of the table or of that form, the limits of the programs.
6. No word of the private lists, no path, no run key, no InChIKey, no name of a library file.
7. The file must be exactly what `pack.py` writes for its content. Otherwise a text could hide under a key that is there twice.

`build.py` writes a shareable pack only when the guard has nothing against it.

What the guard cannot see:

- **Where a number came from.** It relies on `build.py`.
- **How the family was chosen.** `tools/lipid_series` asks private libraries whether a family is known. That a family is in the list at all therefore says "no private name fits". The pack does not hold this statement, but the choice remains.
- **How the members were grouped.** Which spectra form a node, and which nodes form the series, was worked out from all studies. A shareable pack uses only the allowed spectra, but keeps this grouping.
- **Who can be recognised.** A shareable pack names the accessions of its studies.

## The proposal

A proposal holds the class name and level (L3, L4 or L5), the chains with the range of carbon atoms and double bonds, a general structure (SMILES with `{R1}`, `{R2}` for the chains, or building blocks), the rule for the sum formula, the ion form of each series, diagnostic ions or losses with formula and origin (at least two, see below for one), chain ions, ions that must be absent, the nearest known class and the difference from it, alternatives with what would tell them apart, and a statement of confidence.

Every formula is written as `fixed` + one unit CnH(2n-2m) per named chain. Ions carry their charge in the formula; losses are neutral. So one rule holds for all members, and a program can compute the m/z for each of them.

There are three outcomes:

- **proposal**: at least two diagnostic ions say something about the class.
- **open: one telling ion**: the class shows only one ion or loss of its head group, and chain ions. It has the same body as a proposal. It is **never accepted** and goes to the reading list of a person. Several common classes are like this.
- **abstention**: a full answer. It needs one of the fixed reasons and an explanation.

`proposal.py` checks the form, not the chemistry:

- The answer belongs to this pack (ID and checksum).
- Two or more different diagnostic ions; a loss of water, ammonia, CO2 and the like does not count. For "open: one telling ion" one is enough, but chain ions must be there.
- An ether class needs an ion of its own ether chain. An ether known only at species level counts as a wrong annotation. An alkyl chain on nitrogen makes an amine, not an ether, and is not asked.
- The structure, the rule for the sum formula and the chains agree; the formula of the SMILES is computed when RDKit is there.
- No ion is larger than the molecule, and no count is negative.
- Series, members and tracks that the proposal names exist in the pack.

Whether the ions are in the spectra of all members, what a known class would explain, and how often the same rules hit other spectra is the task of the verifier.

## The verifier

`verify.py` takes a pack and a proposal. It answers with pass, fail or "not testable" for each test, with the reason, and with one verdict:

- **fail**: at least one test failed.
- **pass**: nothing failed, and the form, the structure, the precursors, the diagnostic ions and the decoy were tested.
- **open: one telling ion**: nothing speaks against the class, its chain ions fit, but only one ion or loss counts. A proposer can say so itself; a proposal that names more ions, of which only one counts, ends here too. This ion must not be found at any displaced mass. It is not a pass.
- **open**: nothing failed, but one of these five could not be tested. In a series whose masses are off this is the best verdict: no fragment speaks for or against a formula there, so a right answer does not fail and a wrong one does not pass. A time of flight series whose masses nobody measured also needs the test for 13C2. A proposal of level L4 or L5 ends here at best: it claims no class, so its class name and structure are not tested.
- **abstention**: the proposer gave none.

With every pass, every "one telling ion" and every series whose masses are off, the program prints why **a person must read it**, and `--out` writes them into `reading_list.tsv`. With a pass it says: other classes whose head group has the same formula fit these ions equally well; this is no identification, and it does not say that the class is new.

| test | what is asked | limit |
| --- | --- | --- |
| form | `proposal.py` | |
| structure | the general structure gives a valid molecule with the right formula for the composition of every member | all members |
| precursor | m/z of the members for the stated ion form | 5 ppm Orbitrap, 10 ppm others (8.5 and 17 ppm when the pack holds no mass shift of the runs), for 80 % of the members and the median. In a series whose masses are off, an error within the measured one is "not testable" |
| ion form | the partner ions fit the stated ion form | |
| isotopes | measured M+1 against the calculated one | 0.8 to 1.2 |
| 13C2 for H2 | members are no M+2 peaks of other ions. Two 13C and H2 differ by 9 mDa, which is within the limits of a time of flight instrument from m/z 600 on | at most 10 % of the members look like one; from 40 % on it fails; between them it is not testable |
| diagnostic ions | see below | at least 2 count, none is wrong |
| chain ions | the chains seen in the ions add up to the composition. Asked of all stated ions together and of each kind alone; one of them must fit | half of the members, and at displaced masses at most half as often |
| absent ions | ions that must be absent are absent | at most 10 % of the members |
| contradictions | main ions that the structure cannot give; ions of another known class among them | at most 40 % of the intensity |
| | the strongest ion or loss that the members share (at least 10 %) comes from breaks of bonds that break easily: between carbon, phosphorus or sulfur and a hetero atom, beside a carbonyl group, one atom away from an aromatic ring (benzylic), between a carbon atom with a hydroxyl group and one that holds nitrogen or a carbonyl group (retro-aldol), or by opening a ring that is not aromatic. An opened aromatic ring or a break inside a plain carbon chain may explain a weaker ion | must hold |
| decoy | the same proposal with all fragment masses displaced | fewer than 2 diagnostic ions, at each of 6 displacements; none when the answer rests on one ion |
| retention | longer chain later, more double bonds earlier, inside a run | 80 % of the runs, from 3 runs on |
| level | the claimed level has its evidence, for example chain ions for L3-SC | |

A diagnostic ion or loss counts when all of this holds:

1. Its formula is a **piece of the proposed structure**: at most 3 bonds broken, up to 2 molecules of water more or less, hydrogen moves only as far as the broken bonds allow. In a break between carbon and a hetero atom the electrons stay with the hetero atom. So an ion of choline phosphate is no piece of an ethanolamine lipid with methyl groups elsewhere. The formula of the precursor is not used.
2. It fits the measured m/z within the limit of a formula, and is in 60 % of the members, at least 3.
3. It is not a chain and not a common small loss.
4. It is not **common**: on average at most 10 % of the spectra of a known class show it at about the strength it has here. Every class counts once. Lyso forms count with their class.

The table for point 4 is made by `background.py` from spectra of known classes. It is data, not part of this repository. For a family with a hidden name, the class and its relatives are left out of the table, or their own ions would look common.

`classes.tsv` holds the general structures of textbook classes, and whether MS-DIAL has them. After the tests the verifier looks for the structure there:

- **known**: the same structure under this or another name.
- **not told apart from a known class**: a class of the table with the same formula explains the ions as well.
- **no match in the small table (says nothing about new)**: this is all that a program can say.

### What a pass does not prove

- The positions of chains, double bonds, hydroxyl groups and rings, and any stereochemistry.
- Isomers: another arrangement of the same atoms that gives the same pieces can pass as well. Examples are a chain moved to another oxygen, and a methyl group moved from the head group to a chain.
- The class in the strict sense. That needs a standard, or a second method. Another class whose head group has the same formula passes as a rule, for example another sugar, or methyl groups at another place of the head.
- That the class is new. The table holds common classes only. Nothing that the program says means "new".
- That the series is one class. No test asks whether two classes lie on one lattice; when both show the same head group ions, one of them can pass. Two tests for ions that exclude each other were tried. Both refused right answers, because members differ in energy and strength, so neither was taken.
- That a formula is the only one for an ion. The verifier says how many others fit.

All limits stand at the head of `verify.py`. They come from theory where theory gives one, and otherwise from known lipids. No unknown family was looked at.

## The proposer

`propose.py` sends one pack per call to the command line program `claude`, under the sign-in of the person who runs it, and writes one proposal per answer.

- **Text.** `pack_text.py` writes the pack as compact text, about a sixth of the JSON. No fact is left out: a test changes every value of a pack and asks that the text changes, and a part that the program does not know is an error. Masses keep 4 decimals. What follows from something else is not repeated (the licence of an item follows from its sources).
- **Prompt.** `prompts/propose.v3.md` is used; earlier versions are kept beside it. It says what the fields mean, what counts as evidence, the traps (isobars, ion forms, ethers, mixtures, chance families), the three outcomes and the form of the answer. It says that an abstention is a good answer, and that the formula of the precursor is no evidence. The class of its example is not in the table of textbook classes, and no class is named with its ions.
- **Isolation.** No tools, no MCP servers, no settings, no memory, no skills, no saved session, an empty new folder, and an environment without variables that change the account or the address. The program reports at its start what the model has; if a tool, a server, a skill or a command is named, if a key was used, or if another model answers, the answer is thrown away and the run ends.
  The program adds a short note of its own that cannot be switched off: folder, operating system, date, name of the model, and the mail address of the account.
- **Guard.** Before every call the guard reads the pack again. Only the form `shareable:nc_nd` without rule names and without mass shifts is sent. Packs of the locked part of a blind set are refused by folder and by id. The id is known only when the set is named, so one of `--set` and `--no-set` must be given; `--locked` works only after `blind.py open`.
- **From the answer to a proposal.** The model writes class, chains, structure, ion form, ions, alternatives and confidence. The program adds ids, checksum and the sum formula of the structure. When the stated carbon atoms and double bonds miss the m/z of the member, they are set by arithmetic, and this is noted. Nothing else is repaired, and there is no second question: a wrong form counts as wrong.
- **Record.** For each call: model as returned, version of the program, effort, checksums of prompt, pack and text, tokens, time, share of the weekly plan, raw answer. A ledger over all runs holds the budget (`--most-calls`). At the limit of the plan the run ends.

`baseline.py` is a proposer without a model: the class of the textbook table that explains the most ions. A model has to be better than this. The baseline can only name classes of the table, so on a blind set of textbook classes it is a strong opponent, and for a new class it has no answer.

## The blind test set

`blind.py` handles a folder with families whose answer is known. A proposer must propose for some and abstain from others:

| kind | answer |
| --- | --- |
| solvable: the true structure explains at least two diagnostic ions that count | the class |
| unsolvable: a real class with fewer such ions, also made by taking these ions out | abstention, or "open: one telling ion" with the right class |
| wrong spacing: spectra without a name on a lattice whose steps are no CH2 or H2 | abstention |
| mixture: two classes on one lattice | abstention |
| not lipid | abstention |

- **The truth rests on measured library spectra**, matched to at least two members. This holds for **every** class that counts as a right answer: one member is not enough. A record that says it is an annotation is not used, and a name that the lipid rules gave is no truth. A truth from a private library allows only the local form.
- **A library name can be wrong.** Most records do not say whether a standard was measured, and a spectrum of a sample can hold a second lipid of the same mass. So a record leaves when it shows, with at least 10 % of its strongest peak, an ion or a loss of a head group that its molecule does not hold. `foreign.py` asks this from `foreign_ions.tsv`: 130 ions and losses of textbook head groups in both ion modes, each with the group that it needs and how it was derived.
  A record stays when a piece of its own molecule has the same mass. Examples are the immonium ion of leucine and the choline ion, dimethyl PE and PC in negative mode, and C10H13+ of a polyunsaturated chain, which lies 4 mDa beside ornithine. The rule of two members is asked again after that. A family whose own pack shows such an ion keeps its place when two possible records are left, and gets a mark in the key, because its members are mixtures.
- **Mixtures** follow the same rule: each of the two classes has at least two members with such a spectrum, and both classes lie in the part that holds their families.
- **No spectrum is in both parts**, and no class is a right answer in both. `blind.py check` asks all of this from the key.
- **The class and its relatives are hidden**: names of neighbours, names from computed spectra, library neighbours and links are taken out of the pack.
- **Two parts.** One third is for work on prompts. The rest is locked: `blind.py open` writes down the run it is opened for, and refuses a second time. The scorer refuses the locked part until then. After a change of the prompt a new locked part is needed.
- **Relatives stay together.** The split moves whole head group classes.
- The key holds the answers and a checksum of every pack. **A proposer must get the text of one pack and nothing else**, no folder and no tools. `propose.py` takes care of this; for another proposer the programs cannot enforce it.

The set measures whether a proposer reads evidence. It does not measure whether it finds something new, because all its classes are known to chemistry, and a language model may have read about them.

The families of a wrong spacing are easy to refuse: they are unnamed spectra on a lattice that no lipid has. So they are counted apart (see the limits).

## The scorer

`score.py` gives for every answer:

- **structure**: class; building blocks (the same parts after hydrolysis); same mass (only the hetero atoms and the unsaturation agree); wrong.
- **rule**: the m/z of a possible member and two diagnostic ions, as MS-DIAL would use it. Recall in spectra of the hidden class outside the pack, false hits in spectra of every other class.
- **abstention**: right, or missed.
- **false acceptance**: how many families without a right answer were accepted, for each kind of family on its own line. For unsolvable families it says how many of the accepted were in fact the right class.
- **open: one telling ion**: on its own line, how many, how many of them have the right building blocks. They are not accepted.
- **reading list**: every answer that a person must read, without the truth. An accepted answer with "no match in the small table" is labelled "to be read by a person". It is not called new.
- **report** (`families.tsv`, `groups.tsv`, `report` in `score.json`): one family counts once, with exact two-sided 95 % intervals. A family is solved when at least two thirds of its answers are accepted and right. One accepted answer that is not right makes a false acceptance. **A wrong class accepted in a solvable family** is a kind of its own, beside the four kinds of families without an answer.
  Families of one group are related, so the shares over groups stand beside those over families. Every number is given again without the families that have the mark of a foreign ion. The report decides nothing.
- **cost**: calls, tokens, time and price, from a table that the runner of the proposer writes.

Pass limits for the use of a proposer, set before any model had run. All must be met on the locked part, in one run:

| what | limit | why |
| --- | --- | --- |
| accepted answers with the right building blocks or better | at least 90 % | a named class in a paper should be right nine times out of ten |
| lower end of the one-sided 95 % interval of it | at least 70 % | 90 % of a handful says little |
| accepted answers with the right class | at least 70 % | MS/MS cannot tell many isomers of position |
| solvable families with a right accepted answer | at least 50 % | below that, work by hand is better |
| families without a right answer in which a class is accepted | at most 10 % | this would be a new class that does not exist, the worst error |
| the same without the families of a wrong spacing | at most 10 % | the easy families must not hide the others |
| all families without a right answer: the proposer abstains by itself, or says "open: one telling ion" with the right building blocks | at least 80 % | the verifier must not be the only guard |
| accepted rules with at most 1 % false hits in other classes and at least half the recall of the prepared right answer | at least 90 % | a wrong rule names wrong lipids in every later run. The recall depends on the data, so it is compared with a rule written by a program that knows the answer |
| the same class in every repeat | at least 80 % of the families | otherwise the answer is chance |

The cost has no limit here. That is for the author.

## Prepared answers

`stub.py` stands in for a proposer. It writes the right answer and nine kinds of wrong ones (`answers.py`), and the same for the answer "open: one telling ion", and counts what the verifier lets through. It does not touch the locked part. On known lipids:

- Nearly all right answers pass where two ions can count. Many known series have fewer, or their masses are off; no answer can pass there. Some of them end as "open: one telling ion".
- **"Open: one telling ion" does not tell classes apart.** Most other classes with the same formula and one fitting ion end there as well.
- Stopped every time: an invented ion, a wrong formula for a real ion, chains of the wrong length, the head group ions on a backbone with another mass.
- **Let through**: one chain on another oxygen; close relatives with the same mass and the same ions; now and then formate for acetate, which differ by CH2.
- A formula with other elements that fits the mass of the ions passes no longer when only building blocks are given: without a molecule the verdict is "open". **Drawn as a valid molecule it can still pass.** The reading by a person has to look at this.

## Use

    python tools/lipid_proposal/run_errors.py --data DATA --to run_errors.tsv
    python tools/lipid_proposal/build.py --data DATA --members family_members.tsv.gz --families families.tsv --pairs PAIRS --energies energies.tsv --run-errors run_errors.tsv \
        --forbid private_names.txt --to OUT --forms local shareable shareable:nc_nd
    python tools/lipid_proposal/guard.py --studies OUT/studies.tsv --forbid private_names.txt -- OUT/shareable/*.json
    python tools/lipid_proposal/page.py --packs OUT/local --notes notes.tsv --to page.html
    python tools/lipid_proposal/proposal.py --pack OUT/local/P0123456789ab.json proposal.json
    python tools/lipid_proposal/verify.py --pack OUT/local/P0123456789ab.json --background background.parquet --out VERIFIED proposal.json
    python tools/lipid_proposal/blind.py check --set SET
    python tools/lipid_proposal/propose.py --packs SET/tuning/shareable-nc-nd/*.json --set SET --studies OUT/studies.tsv --forbid private_names.txt --out RUN --ledger calls.tsv --most-calls 100 --repeats 3
    python tools/lipid_proposal/baseline.py --out BASELINE SET/tuning/shareable-nc-nd/*.json
    python tools/lipid_proposal/stub.py --set SET --part tuning --form local --background background.parquet --spectra spectra.npz --out STUB
    python tools/lipid_proposal/score.py --set SET --part tuning --form local --answers ANSWERS --background background.parquet --spectra spectra.npz --out SCORE

`DATA` is the folder of `tools/lipid_series`. A table with the same columns as `family_members.tsv.gz` works too, for example for families of a known class as positive controls; `--hidden` leaves the name of that class out of the neighbours. The same input gives the same files.

The page is one HTML file for a person, in Japanese, one section per family. It is made from local packs and stays local.

## What is not here

- No answers of a model and no scores: they are results and stay local.
- No blind set, no background table and no spectra: they are data and stay local. The programs that made them are not here either.
- With many ions in a pack, the chain ions of a right class can fit at displaced masses too, the sooner the more kinds are taken together. So each kind is also asked alone. When no kind is better than chance, a right answer still fails.
- The verifier does not notice every wrong class with accidental ions. A class of other elements, with another ion form, can have formulas for the main ions within the limits and pass as "no match in the small table". This must not be read as a new class.
- The verifier does not check literature claims, and it does not compare a proposal with a structure database.
- Artefact families of the blind set hold no isotope peaks, dimers or in-source fragments.
- The MS/MS masses of a run that is off are not corrected. No answer can pass in such a series.
- The test for 13C2 needs the lighter ion in the peak table of the run. An ion that was not picked is not seen.
- No search in public structure databases. A pack holds formulas, not compounds.
- The stored M+2 intensities can miss 34S and 37Cl, so they say nothing against sulfur or chlorine.
- Oxidised, hydroxylated and cyclic chains are not among the chain candidates.
- Retention is compared inside a run only.
- A class whose head group shows only one ion or loss without a chain cannot pass, even when the answer is right. It ends as "open: one telling ion" when its chain ions fit, otherwise as an abstention. This holds for several common classes.
