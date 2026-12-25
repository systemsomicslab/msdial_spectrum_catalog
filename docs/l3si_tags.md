# L3-SI substructure tags (V1)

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

`tags.tsv` names spectra by unit key and alignment ID, the same keys msemblator results use.
