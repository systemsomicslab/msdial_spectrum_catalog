# Evidence packs and class proposals for unknown lipid families

`tools/lipid_proposal` collects what is known about one family of unnamed spectra that differ by CH2 and H2, and defines the form in which a class may be proposed for it.

    family -> evidence pack -> proposal -> check of the form -> verification by a program -> reading by a person

This tool covers the pack and the check of the form. It contains **no proposer**: no code here contacts a language model or any other service, and a test checks that. Who or what writes a proposal, and what may be given to it, is a decision of the author.

Everything needs numpy and pandas; the build also needs pyarrow; the check of SMILES needs RDKit (without it the check is skipped and the program says so). The core in `src/` does not import any of it.

## Words

| word | meaning |
| --- | --- |
| series | nodes whose precursors differ by n x CH2 + k x H2 and whose MS/MS agree (`tools/lipid_series`) |
| family | one or more series that belong to the same compounds, for example two ion forms |
| member | one composition of a series: `c` carbon atoms and `db` double bonds more than the lightest one. The absolute numbers are not known |
| pack | everything about one family, one JSON file, `lipid-evidence-pack/1` (`pack.schema.json`) |
| proposal | a class with rules that can be tested, or an abstention, `lipid-class-proposal/1` (`proposal.schema.json`) |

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

Two more switches are off for the same reason:

- `:rule_names` lets class names in that the lipid rules of MS-DIAL gave. The rules are public code. But the list of molecules that a run used can be a laboratory library, and then a name rests on it. The guard cannot know which list was used.
- `:run_shift` lets the mass shift of a run be used. It is computed from named compounds, also from private libraries. Without it the precursors keep the error of the run. The limits for fragments do not depend on it.

### What the guard asks

`guard.py` does not trust the pack:

1. Every key must be part of the format. Keys marked `x-share` in the schema are refused unless their switch is given.
2. The policy in the pack must not be wider than the one on the command line.
3. The licence class of every source is worked out again from the table of studies.
4. Every item must name its sources, and its licence must be the strictest of them.
5. Every free word must stand in the public metadata of these studies. All other texts have a fixed form.
6. No word of the private lists, no path, no run key, no InChIKey, no name of a library file.

`build.py` writes a shareable pack only when the guard has nothing against it.

What the guard cannot see:

- **Where a number came from.** It relies on `build.py`.
- **How the family was chosen.** `tools/lipid_series` asks private libraries whether a family is known. That a family is in the list at all therefore says "no private name fits". The pack does not hold this statement, but the choice remains.
- **How the members were grouped.** Which spectra form a node, and which nodes form the series, was worked out from all studies. A shareable pack uses only the allowed spectra, but keeps this grouping.
- **Who can be recognised.** A shareable pack names the accessions of its studies.

## The proposal

A proposal holds the class name and level (L3, L4 or L5), the chains with the range of carbon atoms and double bonds, a general structure (SMILES with `{R1}`, `{R2}` for the chains, or building blocks), the rule for the sum formula, the ion form of each series, at least two diagnostic ions or losses with formula and origin, chain ions, ions that must be absent, the nearest known class and the difference from it, alternatives with what would tell them apart, and a statement of confidence.

Every formula is written as `fixed` + one unit CnH(2n-2m) per named chain. Ions carry their charge in the formula; losses are neutral. So one rule holds for all members, and a program can compute the m/z for each of them.

An **abstention** is a full answer. It needs one of the fixed reasons and an explanation.

`proposal.py` checks the form, not the chemistry:

- The answer belongs to this pack (ID and checksum).
- Two or more different diagnostic ions; a loss of water, ammonia, CO2 and the like does not count.
- An ether class needs an ion of its own ether chain. An ether known only at species level counts as a wrong annotation.
- The structure, the rule for the sum formula and the chains agree; the formula of the SMILES is computed when RDKit is there.
- No ion is larger than the molecule, and no count is negative.
- Series, members and tracks that the proposal names exist in the pack.

Whether the ions are in the spectra of all members, what a known class would explain, and how often the same rules hit other spectra is the task of the verification step.

## Use

    python tools/lipid_proposal/build.py --data DATA --members family_members.tsv.gz --families families.tsv --pairs PAIRS --energies energies.tsv \
        --forbid private_names.txt --to OUT --forms local shareable shareable:nc_nd
    python tools/lipid_proposal/guard.py --studies OUT/studies.tsv --forbid private_names.txt -- OUT/shareable/*.json
    python tools/lipid_proposal/page.py --packs OUT/local --notes notes.tsv --to page.html
    python tools/lipid_proposal/proposal.py --pack OUT/local/P0123456789ab.json proposal.json

`DATA` is the folder of `tools/lipid_series`. A table with the same columns as `family_members.tsv.gz` works too, for example for families of a known class as positive controls; `--hidden` leaves the name of that class out of the neighbours. The same input gives the same files.

The page is one HTML file for a person, in Japanese, one section per family. It is made from local packs and stays local.

## What is not here

- No proposer and no verification of a proposal.
- No search in public structure databases. A pack holds formulas, not compounds.
- The stored M+2 intensities can miss 34S and 37Cl, so they say nothing against sulfur or chlorine.
- Oxidised, hydroxylated and cyclic chains are not among the chain candidates.
- Retention is compared inside a run only.
