# L3-SI substructure tags

There are two versions. **V2** (`l3si-annotate`) writes every tag and says beside it how often that tag was right on
known spectra. **V1** (`l3si-tag`) held back every list that was not precise enough; its runs stay readable. V2 uses
V1's matching, formula candidates, instrument classes and decoys, described from "V1" on.

## V2: every tag, with its error rates

A tag that is wrong in 30 % of the cases still holds information, for a person and for machine learning. So V2
suppresses nothing. A tag is called `L3-SI` where more than 90 % of the tagged known spectra of that collision energy
(CE) are right; the others are a `notice`.

### Two layers

- **Signal tags**: every single product ion or neutral loss of the P2 diagnostics, of the literature and of the lists
  below. Id: `pi.<formula>.<mode>`, `nl.<formula>.<mode>`, or `ion.<m/z>.<mode>` and `nl.<mass>.<mode>` where a list was
  learned on masses. Present: a peak in the window (0.01 Da; the window of its list for a mass) with 1 % or more of the
  base peak.
- **Motif tags**: the rule lists. V1's lists are unchanged and keep their ids. V2 brings back the mined lists that V1
  left out, the lipid lists, and, for a motif without a mined list, its pre-registered rule (`f0`: any of its literature
  ions, gated by the formula). No rule or threshold was fitted for these lists.
- **Lists per precursor type** (`<motif>.<pos|neg>.<type>.v3` and `.v3s`): `select_lists.py` tries literature ions, the
  losses of one to four sugars, and pairs of them, for `[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, formate and acetate
  adducts apart. It counts on VS20, a public library, in two halves of the compounds. `.v3s` lists also allow for the
  lower prevalence of a motif in biological samples (see below).

`tools/ws8_l3si/motif-definitions.json` holds the structure definition (SMARTS) and the literature ions of each motif.
`build_rules_v2.py` joins them with the local lists into the rule file, which also names the tags left out and why.
The rule file and every table made from private libraries stay on the machine.

### Present, absent, not testable

| Code | Meaning |
|---|---|
| `1`, `0` | present, absent |
| `a` | not testable: the tag is defined for other precursor types |
| `f` | not testable: a formula is needed and none is known. Where no peak lies at any item of the list, no formula could make it fire, and the tag is absent |
| `s` | not testable: the ions lie below the lowest fragment m/z of the unit. This is a **proxy** for the scan start, which the raw headers do not hold; units with fewer than 200 spectra have none |
| `m`, `g` | not testable: m/z values without decimals; formula too large for the sub-formula search |
| empty | the tag belongs to the other ion mode |

### Error rates

`measure_rates.py` counts all known spectra where a tag could be tested, not only the tagged ones:

- `wrong` = FP / (TP + FP), `fpr` = FP / (FP + TN), `missed` = FN / (TP + FN);
- per spectrum and per compound (InChIKey first block), with N and a 95 % interval that allows for repeated spectra of
  one compound;
- per compound means: draw a compound, then one of its spectra where the tag could be tested. A compound that is tagged
  in 1 of 100 spectra adds 0.01, not 1, to `wrong` as to the other two rates. `right_compounds` and `wrong_compounds`
  count the compounds tagged at least once. The interval of `wrong` per compound is a bootstrap over compounds;
- in sets that are never pooled: `small` (strict library matches), `lipid` (LBM2), `small_not_vs20` (compounds that the
  development library does not hold) and `vs20` (its out-of-fold results);
- split by DDA/DIA and by instrument class where at least 20 cases exist;
- `missed_rich`: missed among spectra with 5 or more fragment peaks;
- `below_scan_share` and `missed_with_below_scan`: what the scan-start proxy takes out, and `missed` without it;
- `wrong_tight`, `missed_tight` (signal tags): the same with the mass tolerance of the instrument class. A window of
  0.01 Da holds both H2PO4- and HSO4-.

`circular` names the lipid classes whose LBM2 rule demands an ion of the tag. Those lipids were named with that ion, so
their numbers look better than they are. `union.<motif>.<mode>` rows count "any list or single ion of the motif". They
are sums of frozen tags, not fitted rules, and count only spectra whose precursor type every member takes.

For lists under a formula gate the numbers with the library formula are the best case. `pick_known.py` draws known
spectra for MS-FINDER, `known_states.py --msfinder-run` evaluates them as if they were unknown, and
`measure_rates.py --predicted` adds the `predicted` rows, weighted by the drawing probability.

**Mass error of the reference.** A library match is accepted within a fixed window, and at low m/z that can be much wider
than the error of the instrument: 0.01 Da is 40 ppm at m/z 250. A match far from its reference can be another compound.
It would count as a wrong tag, or as a wrong formula, although only the reference is wrong.
`measure_rates.py --max-mass-error Orbitrap/FT=5 QTOF-type=8` counts a known spectrum only if its precursor lies within
that many ppm of its reference, after the shift of its run (`reference_mass.py`). The others are not testable: they are
in no row, CE condition or split. The column `reference_ppm` names the limits. Without the option every known spectrum
counts. The limits are a choice of the user. Chance matches inside them remain, and a true match with a large mass error
is left out too. A predicted formula fails more often there, so the `predicted` rows can look a little better than they
are.

How to read the rates: all known spectra passed a library match. They are cleaner than unknown ones and their compounds
are the well-studied ones, so all rates may look better than they are for unknowns. `wrong` depends on how common the motif is; `fpr` does not.

The rates depend on CE. `ce=<range>` rows hold them for CE up to 20, 20-30, 30-40, 40-50 and above 50.
`missed_with_ion` counts only spectra with the motif where a peak lies at one of the listed ions or losses at least: the
rest of `missed` is spectra that show none of them, which no rule over these ions can find.

### Collision energy

`spectrum_ce.py` reads the CE of every representative spectrum from the MS-DIAL alignment: the MS/MS scan of the spot's
representative file, whose spectrum is the exported one. It is the number MS-DIAL stores, without its sign.

| Files | Number |
|---|---|
| Orbitrap/FT | normalized energy (NCE); for stepped energies their mean |
| SCIEX, Agilent, Bruker, Waters | eV |
| Shimadzu LCMS-9030/9050 | the lower end of the ramp, not its middle: left empty |
| several energies on one DIA window | which one the spectrum has is not certain: left empty |
| 0 | not recorded: left empty |

NCE and eV are not the same scale. One condition is given per tag, and the rates inside it are also given per instrument
class (`range_right_by_class`). With predicted formulas a class with fewer than `min_known` drawn spectra keeps the
value measured with library formulas.

### The CE condition of a tag

`ce_condition.py` looks for one condition per tag: any CE, CE <= X (20 to 45) or CE >= X (20 to 50), in steps of 5.

1. The compounds are split in two halves. On half A the condition with the most right tags is taken among those where
   more than `min_right` (0.9) of the tagged spectra are right.
2. On half B it passes when more than 90 % are right again. `test_wrong`, its interval, `test_n` and `test_compounds`
   are of half B alone. Half B is a clean test of the CE condition, not of the ions of the `.v3` and `.v3s` lists:
   those were chosen on all compounds of VS20, and many compounds of half B are among them. The set `small_not_vs20`
   holds the known compounds that VS20 does not, and is the clean test of the lists. It is smaller, so it does not
   decide the name.
3. Both halves need `min_known` (30) tagged spectra of `min_compounds` (10) compounds; else the result is `few`.
4. The choice and the test are repeated on 500 random splits. A condition that passes in fewer than `min_splits` (half)
   of them is `unstable` and counts as failed.

Right per spectrum and right per compound can differ much. A few common compounds, seen in many studies, make up most of
the tagged spectra, and an unknown is usually another compound. So the table holds two results:

| Columns | More than 90 % right |
|---|---|
| `ce_result`, `test_*`, `range_*` | when every spectrum counts the same |
| `both_ce_result`, `both_test_*`, `both_range_*` | the same, and also when every compound counts the same |

`test_wrong_compound` and `range_wrong_compound` stand beside the shares of the spectra: draw a compound, then one of its
spectra that could be tested. `grade.by_compound` in the rule file says which result gives the name: `true` the second,
`false` the first. `build_rules_v2.py` writes `true`: a tag that is right only for the common compounds gets no name.

With 30 independent spectra a tag that is right in 80 % of the cases passes one test by chance in about 4 % of the
draws, more when its spectra come from few compounds. The interval beside each test says how sure it is.

A condition describes the known spectra; it does not prove an effect of the energy. Where one compound was measured at one
energy only, its wrong tags look like an effect of that energy. Look at the compounds before reading chemistry into X.

### Wide motifs

The wrong compounds of a tag often share a wider group: a thiol for the sulfo tags, guanosine for adenine, an amino sugar
for hexose. `sulfur_oxide` (S with two or more O), `any_sulfur`, `purine`, `polyol` and `p_oxyacid` in positive mode say
that much and no more. They were defined after a look at the wrong compounds of half A; their lists and conditions are
chosen and tested as all others. `any_sulfur` has a list without a formula (`.m0`), because with a known formula an ion
that holds S proves S.

### Prevalence

The share of right tags falls with the share of spectra that hold the motif. Glycosides are far more common in a
library than among the spectra of a biological sample, so an ion that is right in 90 % of the library spectra can be
wrong in most of the sample's, at the same rate of false tags. `.v3s` lists are chosen with the wrong tags of the
library weighted to the prevalence among the known spectra of the campaign. That number is taken from half A only.

### Grade

| Spectrum | Numbers used |
|---|---|
| strict library match | `small`, same formula source |
| LBM2 lipid | `lipid`, same formula source |
| unidentified | `small` with predicted formulas; no `L3-SI` when the `lipid` numbers are known and below the line |

`L3-SI` needs all of: the CE condition passed; the CE of the spectrum is known and meets it; and, where `min_known` or
more known spectra of the instrument class were tagged inside the condition, more than 90 % of them are right. Otherwise the
tag is a `notice`, or `not_measured` with too few known cases, and `grade_reason` says why:

| Reason | Meaning |
|---|---|
| `no_ce` | the condition passed, but the CE of this spectrum is not known; also when the condition is "any" |
| `outside_ce_condition` | the CE of this spectrum does not meet it |
| `below_line`, `unstable_ce_condition` | no condition passed |
| `below_line_on_this_instrument` | it fails on this instrument class |
| `below_line_for_lipids` | unidentified spectrum: the tag passes for small molecules but fails for lipids |
| `ion_demanded_by_lipid_rule` | circular, and it does not pass for small molecules |
| a reason of `grade.withheld` | the tag passes, but its error rate was measured on spectra unlike this one (see below) |

A condition "any" was tested on spectra whose CE is known, so a spectrum without a CE gets no name from it either. This
is a cautious choice: none of the tags of such a spectrum is an `L3-SI`.

The settings are part of the rule file.

**Names withheld from a group.** An error rate holds for spectra like those it was measured on. `grade.withheld` in the
rule file lists the groups where that is in doubt. Their tags stay, with all numbers, and only the name is taken.
`tools/ws8_l3si/withheld-names.json` holds the two groups in use, both for predicted formulas only:

| Reason | Group | Why |
|---|---|---|
| `halogen_in_formula` | the first formula, or the one the tag used, holds F, Cl, Br or I | such formulas are rare among the known spectra behind the rates |
| `chance_matches_too_common` | adenine and purine in negative mode | the same rule moved to wrong masses fires too often on unidentified spectra |

An entry has a `reason`, a `note` (it ends the text of the tag) and `elements`, `motifs` or both; `modes` and
`formula_sources` (`library`, `predicted`, `none`; that of the spectrum) limit it. All conditions of an entry must hold.
To give the names back after a new measurement, take the entry out. That makes another rule file, so `measure_rates.py`
has to write the table for it, and the units are tagged into a new run directory.

### Running

```
python tools/ws8_l3si/build_rules_v2.py --v1 <V1 rules> --mined <TSV> --lipid <folder> \
    --lipid-names <JSON> --class-rules <TSV> [--new-lists <JSON of select_lists.py>] \
    [--withheld tools/ws8_l3si/withheld-names.json] --out <rules>
python tools/ws8_l3si/spectrum_ce.py --units <units.json> --reader <spotce.exe> --work <folder> --out <ce.tsv>
python tools/ws8_l3si/known_states.py --rules <rules> --units <units.json> --out <states.parquet>
python tools/ws8_l3si/measure_rates.py --rules <rules> --states <states.parquet> --ce <ce.tsv> ... --out <rates.tsv> \
    [--max-mass-error Orbitrap/FT=5 QTOF-type=8]
python -m msdial_spectrum_catalog.cli l3si-annotate --rules <rules> --rates <rates.tsv> --ce <ce.tsv> --out <run dir> \
    --devset <units.json> [--msfinder-run <run dir> ...] [--msemblator-run <run dir> ...] [--workers N] [--skip-done]
```

With `--skip-done`, units already tagged with the same rules, input files and formulas are left out, so an interrupted
run goes on with the same command, and a run with more formulas repeats only the units that got some. The second pass
always covers the whole run directory.

Without `--devset` and `--units`, `l3si-annotate` only applies a new table of rates or CE to a finished run. Without
`--ce` no tag gets the name. A table that was
measured with another rule file is refused.

| File | Holds |
|---|---|
| `units/<unit>/states.tsv.gz` | one row per spectrum, one column per tag, with the codes above |
| `units/<unit>/tags.tsv` | one row per present tag: item, expected and observed m/z, error in mDa and ppm, relative intensity, formula source and rank, formula source of the spectrum and elements of its formula, decoy numbers, CE, rates of that CE range (`rate_ce`; `all` where it has too few cases), CE condition and its test, grade, reason and text |
| `units/<unit>/present.tsv`, `unit.json` | what the second pass reads |
| `tag_dictionary.tsv` | one row per tag and ion mode: name, motifs, ions and losses, rule, tolerance, source, SMARTS, rates, counts of the run |
| `tag_rates.tsv` | the full table of rates that was used |
| `strata.tsv`, `summary.json` | decoy numbers per stratum (motif lists only), counts per tag and grade, tags left out |

The text of a tag reads like "Hexose tag (CE 30-40: wrong A % of N spectra, B % of M compounds; missed C % of K;
right at CE >= X)". Its numbers come from the table. Tables of absences are kept wide, because one row per spectrum and absent
tag would make a table far larger than all others together.

## V1

L3-SI attaches substructure tags (a hexosyl unit, a sulfo group, a phosphoethanolamine head group, and so on)
to representative MS/MS spectra from rules over fragment ions and neutral losses. A tag says that the spectrum
carries the fragments of that substructure. It is not an identification, and it says nothing about where the
substructure sits.

V1 is the first catalog-wide version. It applies a frozen rule file to every representative MS/MS of every unit,
estimates a false discovery rate per stratum from mass-shifted decoys, and attaches a tag only where the estimate
and the measured precision of the list both pass.

## The rule file

The rules come from local evaluations on private and unpublished spectra, so the rule file is never committed.
`tools/ws8_l3si/build_rules_v1.py` builds it from those evaluation outputs, and every run records its sha256. The
file holds:

- **formula lists**: items are fragment-ion formulas (`pi:`) or neutral-loss formulas (`nl:`). They are tested
  under each of the spectrum's top-K precursor formula candidates: a fragment counts only if a peak matches the
  candidate's sub-formula within the instrument tolerance, outside the precursor window, and is not an isotope of
  a stronger explained peak. K is 1 or 2, depending on the list and the neutral mass. These lists apply to
  `[M+H]+` or `[M-H]-` spectra.
- **mass lists**: items are product-ion m/z (`ion:`) or loss masses (`nl:`) with fixed windows and no formula gate.
  The V1 lipid head-group lists are of this kind and are marked provisional.
- A rule has one or two items. The first item must reach the rule's relative intensity, and the second must reach
  0.01.
- The rule file also holds each list's measured precision and its source, the K rule, the instrument tolerances,
  the decoy shifts, and the emission bar.

## Formula candidates

- Spectra with a strict reference match or an LBM2 lipid match take the library hit's formula as their only
  candidate, when the hit's reference adduct is given and equals the spectrum's precursor type
  (`gate_source=library`).
- Other spectra take their candidates from msemblator's MS-FINDER formula list, in MS-FINDER's order, joined by
  `name_map.tsv` (`gate_source=msemblator`). A chunk is used only when all of these hold:
  - the run has a batch plan;
  - the chunk's input checksum equals the one the plan recorded;
  - its run record says the name map is complete;
  - the driver finished, with exit code 0 or 1;
  - its MS-FINDER formula step did not fail.
  Skipped chunks are counted by reason in `msemblator_formulas.json`.
- Spectra without such a list can take the list of MS-FINDER run alone (`gate_source=msfinder`), see
  [Formulas from MS-FINDER alone](#formulas-from-ms-finder-alone). Where both exist, msemblator's is used.
- Spectra with none of these are skipped by formula lists and counted as `no_formula:<list>`.

## Acquisition and instrument class

- Acquisition is the mode MS-DIAL ran the unit with, from the run manifest. SWATH and AIF count as DIA.
- The instrument class sets the formula tolerance. It comes from the raw file headers when they name a mass
  spectrometer, because a repository's declared instrument is sometimes the LC system or another instrument of the
  same study. Otherwise the declared text decides. `unit.json` keeps both and `instrument_class_source`.
- Headers that name two classes give `other`.

`ms2_analyser` in `tags.tsv` says where the instrument can have measured MS/MS: `TOF`, `Orbitrap/FT` or `unknown`.

- It is read from the model alone, first from the raw file headers, else from the declared instrument. It is not a
  record of the scans.
- `unknown` covers the hybrids with a linear ion trap (LTQ FT, LTQ Orbitrap, Velos, Elite, Fusion, Lumos, ID-X, IQ-X
  and others), every model the code does not know, and headers that disagree. Fragments measured in an ion trap are
  too coarse for the formula lists, so read those tags with care or leave them out.
- It changes no tag and no FDR estimate. `summary.json` counts units, fires and emitted tags for each value.

## Decoys and the emission decision

For every list, each decoy shifts every item of the list by the same odd integer mass (±3 to ±11 Da).

- A formula decoy item is the real item's theoretical m/z under the candidate, moved by the shift. For a loss, that
  is measured from the candidate's theoretical precursor m/z.
- It counts only on a peak that a real item could also use, and only if a valid sub-formula of the candidate
  explains that peak. Thresholds are compared exactly as for real items.
- A shift is not used for a list when it would move one item to within twice the widest window of another item of
  the same list.

Pass 2 pools every unit of the run and works per stratum, where a stratum is (list, ion mode, DDA/DIA, formula source).
The formula source is `library`, `predicted` (msemblator or MS-FINDER alone) or `none` (mass lists). Identified and
unidentified spectra are different populations, so an estimate for one must not decide about the other. It counts:

- N, the eligible spectra;
- T, the real fires;
- for each shift, the decoy fires.

From these it reports two FDR estimates:

- `fdr_decoy_ratio` is the median over shifts of decoy fires / T. It is reported, but it overstates FDR where true
  positives are common, because shifted items also land on genuine fragments of true positives.
- `fdr_background` is the median over shifts of the decoy firing rate among non-fired spectra, times N / T. It is
  the expected number of chance fires divided by the real fires, and it is the gate.

A tag is emitted when all of these hold:

- the list's measured precision is at least `emission.min_precision` (0.9);
- its stratum has at least `emission.min_fired` real fires (20);
- the stratum's `fdr_background` is at most `emission.max_fdr` (0.10).

`fdr_background` is not estimable when every eligible spectrum fired, and a list may have no usable shift. Neither
case is emitted. Fires that are not emitted are still written, with the reason:

- `measured_precision_below_bar`
- `too_few_fires_to_estimate_fdr`
- `no_usable_decoy_shifts`
- `fdr_not_estimable`
- `fdr_above_bar`

## Formulas from MS-FINDER alone

Most unidentified spectra need no formula: a formula list can fire only where a peak lies at one of its items.

```
python -m msdial_spectrum_catalog.cli l3si-select --rules <rules.json> --devset <units.json> --out <list.tsv> \
    [--exclude-units <keys.txt>] [--max-mz 650] [--workers N]
python -m msdial_spectrum_catalog.msfinder_batch plan --units <units.json> --list <list.tsv> --run <run dir>
python -m msdial_spectrum_catalog.msfinder_batch run --run <run dir> --msfinder <folder> --param <method file>
python -m msdial_spectrum_catalog.cli l3si-tag ... --msfinder-run <run dir>
```

- `l3si-select` lists the unidentified spectra where some formula within 10 ppm of the precursor could make a list or
  one of its decoys fire. The bound is checked against the matcher in the tests. Leaving the other spectra out makes N
  smaller and `fdr_background` larger, never smaller.
- `msfinder_batch plan` writes the listed spectra in chunks, one ion mode per chunk, without any library identity.
- `msfinder_batch run` runs the chunks one at a time and skips the done ones. A run is tied to one program, method file,
  structure database and formula database by their sha256, because the databases are part of the formula score. To
  compare two databases, make two runs.
- The method file names the databases with `StructureDbFileName` and `FormulaDbFileName`. The console must report that
  it read these files (`Databases-<number>.txt`), otherwise the chunk fails. Without the keys, the folder must hold one
  file of each kind.
- The console computes structures even with `StructureFinder=False`. `TryTopNMolecularFormulaSearch=0` leaves that step
  empty and does not change the formulas.
- The reader uses a chunk only when its record is complete, its input is the planned one, its setup is the run's, and
  its result table is unchanged. Skipped chunks are counted by reason in `msfinder_formulas.json`.

## Running

```
python -m msdial_spectrum_catalog.cli l3si-tag --rules <rules.json> --out <run dir> \
    (--devset <devset.json> | --units <unit_key>=<output dir> ...) \
    [--msemblator-run <run dir> ...] [--msfinder-run <run dir> ...] [--workers N] [--skip-done]
python -m msdial_spectrum_catalog.cli l3si-finalize --rules <rules.json> --out <run dir>
```

`l3si-tag` runs both passes. Units can be tagged into one run directory over several calls, and pass 2 pools every
unit in it. Each call is appended to `run.json` and to the two formula records. A run directory holds one rule file and
one tagger version: mixing them is refused. Re-tagging a unit replaces its outputs. `l3si-finalize` reruns pass 2
alone. The run directory may not be under the analysis root.

`--devset` also takes a plain JSON list of units with `unit_key` and `workspace`. With `--skip-done`, units already
tagged into the run directory from the same alignment files and rule file are left out, so the same command with a
longer list tags only the new units. A unit that could not be read is written as `unit_skipped` with its reason, and
is tried again by the next call.

`tools/ws8_l3si/check_known.py` counts, per list, how many fired tags are right on spectra with a strict reference
match or an LBM2 lipid. It needs RDKit, writes counts only, and its output stays local.

The formula lists were calibrated on small molecules. On lipids they can fire on chain losses and on inositol, so the
check gives small molecules and lipids apart.

| File | Holds |
|---|---|
| `run.json` | per tagging call: code commit, rule file sha256, dev-set sha256, msemblator runs, units, command |
| `msemblator_formulas.json`, `msfinder_formulas.json` | per tagging call: chunks used and skipped (with reasons), checksums of the formula results |
| `units/<unit>/unit.json` | rule file sha256, eligible and fired counts per stratum, skips, tolerance class, decoy shifts, input checksums |
| `units/<unit>/fires.tsv` | every spectrum where a list or one of its decoys fired, with the decoy bits |
| `units/<unit>/tags.tsv` | real fires with the matched peaks, `ms2_analyser`, the stratum's FDR estimates, `emitted` and `reason` |
| `strata.tsv`, `summary.json` | per-stratum N, T, decoy counts, FDR estimates and the emission decision |

In both versions `tags.tsv` names spectra by unit key and alignment ID, the same keys msemblator results use.
