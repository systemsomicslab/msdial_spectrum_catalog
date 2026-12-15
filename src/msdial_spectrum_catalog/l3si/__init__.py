"""L3-SI V1: substructure tags on representative MS/MS spectra.

A tag says that a spectrum carries a named substructure (a hexose, a sulfate, a phosphoethanolamine head group),
taken from frozen rule lists whose precision was measured beforehand (WS8 handback 34-44). V1 applies the lists to
every representative spectrum of a reanalysis unit, gates the formula-based lists by the spectrum's own formula
candidates (msemblator's MS-FINDER list, or the library hit's formula), and attaches a tag only where the list's
measured precision and a campaign-wide target-decoy FDR estimate both meet the V1 bar.

The package is standard-library only. The rule file itself is local (it is derived from private evaluation data)
and is identified by its sha256.
"""
