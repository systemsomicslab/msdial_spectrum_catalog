# Neighbours in an MS/MS network

`tools/ms2_neighbours` finds pairs of similar MS/MS spectra in a large node table (one row per distinct MS/MS) and says
which of them may be used as evidence for a compound class. It reads no names and no structures for the search, uses no
precursor formula and no language model. This page describes the method. It holds no results, and the table of rare
fragments that a calibration needs is not part of the repository.

The programmes need numpy, pandas, pyarrow and numba. Without numba they run in plain Python, which is only useful for tests.

## When two spectra are neighbours

Both spectra have the same polarity. All limits stand in `neighbour_rule.py`.

| condition | rule A | rule B | why |
| --- | --- | --- | --- |
| modified cosine | >= 0.70 | >= 0.80 | similarity, with fragments that move by the precursor difference |
| matched peaks | >= 6 | >= 6 | a high score from two or three peaks says little |
| rare matched peaks | >= 1 | >= 2 | most wrong pairs share only small ions that very many compounds have |
| precursor difference | 0.01 to 400 Da | same | pairs closer than 0.01 Da are kept in a column of their own (`same_mass`): isomers, or one compound twice |
| both precursors | >= 400 | same | below that, small fragments decide the score |
| not co-eluting | one run, 0.1 min | same | such spectra can share fragments because the ions were broken together, or be two ions of one compound |

Every pair of rule B is a pair of rule A.

**Score.** The kernel `gnps.modified_cosine` with greedy assignment (`docs/similarity_kernels.md`), tolerance 0.025 Da, on
square roots of the intensities. Peaks below 1 % of the base peak (of the whole spectrum, the precursor included), above the
precursor, or within 17 Da of it are left out first. Two precursors closer than the tolerance are compared in place only. The number of peaks is not limited.

**Rare.** A fragment is rare when fewer than 0.2 % of all spectra of the polarity have it. A match in place is judged by
the fragment, a shifted match by the neutral loss, both read from the lighter spectrum. `rare_fragments.py` makes the table.
Make it once from many different samples and keep it: pairs that were found with two tables cannot be compared, and a
small or one-sided collection gives a wrong idea of what is common. The limits above were chosen together with one such
table. With another table their precision has to be measured again.

**Search.** An index of fragments and neutral losses gives, for each spectrum, the heavier spectra that share enough rare
peaks, then an upper bound of the cosine, and only what is left is compared exactly. No pair is lost.

## Steps

| step | programme | makes |
| --- | --- | --- |
| 0 | `rare_fragments.py --nodes NODES --out rare` | `rare_pos.npz`, `rare_neg.npz`; once |
| 1 | `find_neighbours.py --nodes NODES --rare rare --out OUT/n [--adduct]` | pairs of rule A with a mark for rule B; nodes; settings with checksums of the tables |
| 2 | `mark_coeluting.py --nodes NODES --pairs OUT/n` | the column `coeluting` |
| 3 | `count_neighbours.py --pairs OUT/n` | counts of nodes with a neighbour, by rule, filter, state of the adducts and kind of neighbour |

`NODES` is a folder with `nodes.parquet` (`ion`, `mz`; optional `known`, `lipid`, `unknown`, `adduct`), `node_raw.npz` (`off`, `mz`,
`it`: the uncleaned peaks) and, for step 2, `node_runs.npz` (`ptr`, `run`, `rt`). For steps 0 and 1 one table with the
columns `ion`, `mz`, `peaks_mz`, `peaks_it` will do; step 3 then needs `--no-runs`, and its rows say that co-elution was not
checked. `node_tables.py` describes the formats. The two filters (400 and co-elution) are applied in step 3 and not in step 1,
because pairs that miss them can serve other questions. The same input gives the same files.

## Adducts

Two ion forms of one kind of compound break in different ways, so a pair of two different adducts is weaker evidence.
`--adduct` adds the state of each pair and changes nothing else.

- A node with a trusted annotation has the adduct of the spectra that carry this annotation, if they agree.
- In other nodes only spectra without any name are asked, because an adduct that comes with a suggested name was copied
  from the library record. MS-DIAL writes `[M+H]+` or `[M-H]-` when it finds nothing better, so this default is no evidence.
  Another adduct is known when all that differ from the default agree and at least half of these spectra carry it.
- `same` and `different`: both adducts are known. `unknown`: at least one is not. Most pairs with an unannotated node are `unknown`.

## What a neighbour may be used for

- **Rule B, the neighbour is an annotated lipid, and the adducts are not known to differ**: the two compounds have the same
  class or share a substructure.
- **Rule A, and rule B with any other neighbour**: grouping of spectra. A statement about the compound needs a second line of
  evidence, for example a homologous series, a class ion, or several neighbours that agree.
- **Neither rule** says that two compounds are close analogues.

## What to keep in mind

- A precision that was measured on annotated spectra is a precision for classes that the annotation knows. For a class that it
  lacks, remove all links within the class of the query and measure again. That value is the one to report for a new class.
- When most labels come from the same lipid rules on both sides, the precision is partly an agreement of the rules with
  themselves. Report it for pairs of library spectra too.
- Give intervals that resample chemical groups and laboratories. A few large lipid classes can hold much of the weight,
  and intervals over compounds alone are then too narrow.
- Leave out library records whose peaks all have the same intensity. Their score says nothing about measured spectra.
- The link between two unannotated spectra cannot be tested with labels.
- Check the instruments you use one by one. A result for one maker does not hold for another without a test.

Tests: `tests/test_ms2_neighbours.py`, on invented spectra: the score against the reference kernel of this package, the search
against comparing every pair, each condition with a case that passes and one that fails, and the whole way through the four
programmes. They run without numba and pyarrow, and are skipped where numpy or pandas is missing.
