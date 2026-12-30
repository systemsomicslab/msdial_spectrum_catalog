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
| 3 | `edges.py --out DATA` | pairs of nodes with similar MS/MS on the CH2 / H2 lattice, and their order of retention |
| 4 | `evaluate.py --out DATA --to RESULT --what chance` (then `hidden`, `non-lipid`, `gates`) | the tests that can fail |
| 5 | `find.py --out DATA --to RESULT --chance RESULT/chance.json --non-lipid RESULT/non_lipid.json` | series, families, ranked table, members with study, run and alignment ID |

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
| `in_source` | its members are fragments in the MS/MS of co-eluting known compounds |
| `lipid_evidence` | it has neither ions of fatty chains above their chance level nor the mass defect of lipids that a rule names (5th to 99.5th percentile) |

Series that are the same compounds as another ion form, as a fragment, in the other polarity of the same study, or on the
same lattice are joined into one family.

## Rank

One point each: 2, 5 and 15 studies; both polarities; 10 or more pairs in the right order (90 %); order seen in 3 studies;
fatty chain ions; 8 compositions; a shared ion or loss; absent from blanks; two instrument makers. Bands: A 8 or more,
B 6 to 7, C 4 to 5, D less.

## What the numbers do not say

- The chance level (wrong spacings instead of CH2) counts series that arise by accident of mass. Homologues of other
  compounds have the right spacing, so it says nothing about them. `--what non-lipid` does, from the few families that a library names.
- `lipid_evidence` by mass defect alone is weak below about m/z 450.
- Pairs whose order of retention cannot be predicted (one more double bond for two more carbon atoms) do not link a
  series, so highly unsaturated members can be missing.
- A spectrum and the isotope of a neighbouring species can fall into one node (0.01 Da). The node fails `isotope` when half of its spectra do.
- Ion trap MS/MS are kept in the node table and are not used for series.

Tests: `tests/test_lipid_series.py`, on invented data, including the whole way from alignment tables to the ranked list.
They are skipped where numpy, pandas or scipy is missing and run without numba and pyarrow.
