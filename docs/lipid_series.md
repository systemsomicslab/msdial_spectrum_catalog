# Homologous series of lipid-like MS/MS without a class

`tools/lipid_series` looks for homologous series (same head group, chains of different length and unsaturation) among
representative MS/MS that no lipid rule and no measured library spectrum names. It writes a ranked table of families with
numbers only. It proposes no structure and uses no language model. Precursor formulas are not evidence anywhere.

The programmes need numpy, pandas, scipy, pyarrow and numba. They only read the MS-DIAL results.

## Steps

| step | programme | makes |
| --- | --- | --- |
| 1 | `extract.py --runs valid.json --out DATA` | one table per run, from the alignment table; the corrected table where a run has one. A run that did not change is not read again |
| 1b | `context.py --out DATA --catalog CATALOG.sqlite` | species, chromatography and acquisition mode per run; the catalog is opened read only |
| 2 | `nodes.py --out DATA [--marks marks.tsv --marked-runs runs.tsv]` | one node per distinct MS/MS, with the tests of single spectra |
| 2b | `heights.py --out DATA` | the height of every representative MS/MS in every file, blanks left out: needed to tell two ions of one compound |
| 3 | `edges.py --out DATA` | pairs of nodes with similar MS/MS on the CH2 / H2 lattice, and their order of retention |
| 4 | `evaluate.py --out DATA --to RESULT --what chance` (also `limits`, `hidden`, `non-lipid`, `background`, `gates`) | the tests that can fail |
| 5 | `find.py --out DATA --to RESULT --chance RESULT/chance.json --non-lipid RESULT/non_lipid.json --background RESULT/background.json [--neighbours PAIRS]` | series, families, ranked table with false shares, members with study, run and alignment ID |

The same input gives the same files. `find.py --off TEST[,TEST]` switches tests off.

## Tests of a single spectrum

| name | a spectrum fails when | the limit comes from |
| --- | --- | --- |
| `fragment_fit` | another ion is left in the isolation window, the stored precursor is not, and the neutral losses fit the other ion | common neutral losses |
| `isotope` | a co-eluting lighter ion lies 1 to 4 x 1.00335 Da below (or 1.9970 Da: 37Cl, 41K) and is strong enough | natural abundance, 3 x the highest ratio |
| `isotope_window` | an isotope of a co-eluting neighbour is at least twice as strong in the isolation window | natural abundance |
| `isotope_twins` | small fragments have 13C twins far above the natural ratio | natural abundance |
| `charge` | the charge is 2 or more by ion form, half-unit partner or fragments above the precursor | masses |
| `dimer` | the ion is two molecules, equal or different, that co-elute | masses, heights |

A node fails when at least half of its spectra fail. MS/MS of a stronger ion close by are left out before the nodes are made.

## Tests of a series

A series has at least 4 compositions with at least 2 carbon numbers on one lattice (3 ppm Orbitrap, 5 ppm time of flight,
2 to 4 mDa per pair), and longer or more saturated members elute later in runs that order chains. It fails a test when at
least half of its compositions do.

| name | a series fails when |
| --- | --- |
| `blank` | its height in the blanks is at least 1/3 of the upper quartile of the samples (studies with blanks only) |
| `contaminant` | masses and a diagnostic ion fit a class of `contaminants.tsv` (source per entry) |
| `polymer_unit` | its ions or its fragments form rows of 4 or more that differ by a repeat unit |
| `peptide` | its MS/MS hold ions of 3 or more amino acids |
| `retention` | fewer than 80 % of at least 5 pairs elute in the right order |
| `known_class` | its members are linked to one class that a rule names |
| `known_non_lipid` | its members are linked to library spectra of other compounds, more than to lipids |
| `other_ion_form` | its members co-elute with known compounds of which they are another ion form |
| `ion_of_named_class` | its members co-elute (0.05 min) with members of one named class at one mass difference, whatever it is (window of 4 mDa), and the heights of both agree over the files of the run (log heights, r >= 0.9, at least 8 files); in at least 3 compositions |
| `in_source` | its members are fragments in the MS/MS of co-eluting known compounds |
| `unspecific` | its members are as similar (modified cosine 0.7, 4 fragments) to more than 0.3 % of random nodes that lie 10 to 60 Da away and off the lattice |
| `lipid_evidence` | it has neither ions of fatty chains above their chance level nor the mass defect of lipids that a rule names (5th to 99.5th percentile) |

Series that are the same compounds as another ion form, as a fragment, in the other polarity of the same study, or on the
same lattice are joined into one family. So are two series of unknown compounds with one mass difference and the same height
profile (the rule of `ion_of_named_class`, in at least half of the compositions of the smaller one): two ions of one compound,
also when the ion form is in no list.

### Basis of the limits

`evaluate.py --what limits` measures it on named compounds and on all nodes, never on the list.

- r >= 0.9: about two of three pairs of two ion forms of one named lipid reach it, and about one of twenty pairs of
  co-eluting lipids of different classes. So the test misses ions, and it needs the constant mass difference beside it. It
  finds about half of the series of named lipids in a second ion form. Its chance level is the same test at displaced retention times (`--what chance`).
  Runs with fewer than 8 files cannot be tested. A difference on the lattice counts too: an amine adduct differs from the ammonium adduct by n x CH2.
- 0.3 %: a node has a few hundred other unnamed nodes on its lattice. At 0.3 %, about one of them is similar by accident.
- From masses or natural abundance: isotopes, ion forms, charge, dimers, isotope twins. From lipids that a rule names: 80 % right order, the window of the mass defect.
- **Without a measured basis**, set by judgement: modified cosine 0.7 with 4 fragments, the blank ratio of 1/3, "at least half of the compositions" in every test, the points and the bands.
- The limits r >= 0.9 and 0.3 % were proposed by a reviewer who had seen an earlier list. Their basis was measured afterwards and they were not changed.

## Rank

One point each: 2, 5 and 15 studies; both polarities; 10 or more pairs in the right order (90 %); order seen in 3 studies;
fatty chain ions; 8 compositions; a shared ion or loss; absent from blanks; two instrument makers. Bands: A 8 or more,
B 6 to 7, C 4 to 5, D less.

## Marks, candidates and false share

- `blank_status`: `passed` (one series of the family has blanks for at least half of its compositions, and passes), `partly` (fewer), `not tested` (none).
- `dia_negative`: every series of the family is negative and comes from data independent MS/MS. Such series miss the chance level of
  10 % and are left out of the headline counts in `gates.json`.
- `strict`: ions of fatty chains, no close known class, blank `passed`, not DIA negative, band A to C. Series that are DIA negative lend no evidence to it.
- "Close known class": at least half of the members reach a modified cosine of 0.6 with one class that a rule names, and the median of the best
  values of these members is 0.7 or more. This leaves out at least as many families as "half of the members reach 0.7".
- A family can be `strict` and still be an ion of a named lipid that `ion_of_named_class` misses (see the next section). Read every one before use.
- `wide`: bands A and B, not DIA negative.
- `false_share` with `false_share_low` and `false_share_high` (5th to 95th percentile): the expected share of families of the same band that are no lipid compounds of
  their own. It combines, as if they were independent, families at wrong spacings, background among the families without a passed blank test
  (the share at blank level where a blank exists), and compounds that are not lipids. The last part is one share for all bands: too few families have a name to tell the bands apart.
  Doubtful names (no formula, or a long-chain formula) count half; in the range their weight runs from 0 to 1.
- `neighbour_members`, `neighbour_members_same_adduct`, `neighbour_classes` (with `--neighbours`): members with an annotated lipid among their neighbours in the molecular network, not co-eluting and both
  above m/z 400, and the classes of these lipids. A pair with two different known adducts is left out; [M+H]+ and [M-H]- of an unnamed ion do not count as known. This is evidence for
  "same class or shared substructure" only. It is no test and gives no point.

## What the numbers do not say

- A passed `retention` test is no proof for a small series. When the retention times are shuffled inside the runs, about a third of the families still pass: a series is only made
  of pairs in the right order, and few pairs are left to test it.
- The search finds large classes. Of the known classes with fewer than 20 species only one in four or five is found again when its names are hidden (`--what hidden`), and only a small part
  of the members of a class ends up in a passing series. A class that is not in the list can still be in the data.
- `unspecific` costs classes whose MS/MS are little more than one common head group ion. A new class that shows little more than the phosphocholine ion looks like phosphatidylcholine and is lost.
- `ion_of_named_class` can remove a real series that varies between samples like a named class at the same retention time.
- Two amino acids are not tested. A rule from residue masses with immonium and y1 ions had almost no chance hits but found fewer than half of the known dipeptides, the share that was demanded beforehand. Series of dipeptides can therefore still be in the list.
- The chance level (wrong spacings instead of CH2) counts series that arise by accident of mass. Homologues of other
  compounds have the right spacing, so it says nothing about them. `--what non-lipid` does, from the few families that a library names.
- The false share leaves out other ions of named lipids that `ion_of_named_class` misses. The main reason is that the lipid has no name in its other
  ion form in enough compositions of the series; few files and weaker correlation come second. The true share can be clearly higher.
- `lipid_evidence` by mass defect alone is weak below about m/z 450.
- Pairs whose order of retention cannot be predicted (one more double bond for two more carbon atoms) do not link a
  series, so highly unsaturated members can be missing.
- A spectrum and the isotope of a neighbouring species can fall into one node (0.01 Da). The node fails `isotope` when half of its spectra do.
- Ion trap MS/MS are kept in the node table and are not used for series.

Tests: `tests/test_lipid_series.py`, on invented data, including the whole way from alignment tables to the ranked list.
They are skipped where numpy, pandas or scipy is missing and run without numba and pyarrow.
