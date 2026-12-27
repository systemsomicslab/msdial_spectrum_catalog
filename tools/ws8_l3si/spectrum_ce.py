"""Collision energy (CE) of every representative MS/MS of the given units, read from the MS-DIAL alignment.

usage: python tools/ws8_l3si/spectrum_ce.py --units <units JSON> --reader <spotce.exe> --work <folder> --out <ce.tsv>

The representative spectrum of a spot is the MS/MS of its representative file. MS-DIAL keeps the scan and its CE in
`AlignResult-*_PeakProperties`; `spotce` reads both. The units are read only, by at most two readers, and a unit whose
table lies in <folder> is not read again.

`ce` is the energy a tag is judged at, `ce_file` the number in the file:
- the sign is dropped (SCIEX stores negative energies in negative mode), and 0 means not recorded;
- Orbitrap/FT files hold the normalized energy (NCE), for stepped energies their mean; TOF files hold eV;
- Shimadzu files hold the lower end of the energy ramp and not its middle, so `ce` stays empty;
- where a DIA method puts several energies on one precursor window, the stored number does not tell which one the
  exported spectrum has, so `ce` stays empty.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from msdial_spectrum_catalog.l3si.sources import unit_metadata  # noqa: E402
from msdial_spectrum_catalog.msemblator_batch import load_units  # noqa: E402
from msdial_spectrum_catalog.msemblator_export import latest_alignment_stem  # noqa: E402

COLUMNS = ("unit_key", "alignment_id", "ms2_scan", "ce_file", "ce", "ce_unit", "ce_note")
UNITS = {"Orbitrap/FT": "NCE", "QTOF-type": "eV"}


def used_energy(value: str, several: str, acquisition: str, instrument_class: str, models: str) -> tuple:
    """(CE or None, its unit, why it is empty)."""
    ce = abs(float(value or 0))
    if not ce:
        return None, "", "not recorded"
    if "SHIMADZU" in models.upper() or "LCMS-90" in models.upper():
        return None, "", "lower end of a ramp"
    if acquisition == "DIA" and ";" in several:
        return None, "", "several energies in one precursor window"
    unit = UNITS.get(instrument_class, "unknown")
    stepped = unit == "NCE" and ce % 1 > 0.01      # a mean of steps; a whole number may be one too
    return ce, unit + " mean of steps" * stepped, ""


def readable(path: Path) -> str:
    """The path in the form that .NET opens beyond 259 characters; Windows opens no longer one otherwise."""
    text = str(path)
    return "\\\\?\\" + text if len(text) > 240 and text[1:3] == ":\\" else text   # the reader adds "_PeakProperties"


def read(units: list, reader: Path, work: Path) -> dict:
    """Run the reader over the units without a table; {unit_key: error} of those that failed."""
    jobs, failed = [], {}
    for unit in units:
        key, output = unit["unit_key"], Path(unit["output_dir"])
        if (work / f"{key}.tsv").exists():
            continue
        found = list(output.rglob(f"{latest_alignment_stem(output)}.arf2"))
        if len(found) == 1:
            jobs.append(f"{key}\t{readable(found[0])}\t{work / (key + '.tsv')}\n")
        else:
            failed[key] = f"{len(found)} alignment files"

    def run(part: list) -> str:
        return subprocess.run([str(reader)], input="".join(part), capture_output=True, text=True, encoding="utf-8",
                              check=True).stdout

    with ThreadPoolExecutor(2) as pool:
        for text in pool.map(run, [part for part in (jobs[0::2], jobs[1::2]) if part]):
            failed.update({line.split("\t")[0]: line for line in text.splitlines() if "\tok\t" not in line})
    return failed


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--units", "--reader", "--work", "--out"):
        parser.add_argument(name, required=True, type=Path)
    args = parser.parse_args()
    units, _ = load_units(args.units, [])
    args.work.mkdir(parents=True, exist_ok=True)
    failed = read(units, args.reader, args.work)
    counts: dict = {}
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for unit in units:
            key = unit["unit_key"]
            if key in failed:
                continue
            meta = unit_metadata(unit)
            models = " ".join([*meta["header_models"], meta["instrument"]])
            with (args.work / f"{key}.tsv").open(encoding="utf-8", newline="") as source:
                for row in csv.DictReader(source, delimiter="\t"):
                    if not row["ms2_scan"] or int(row["ms2_scan"]) < 0:
                        continue
                    ce, name, note = used_energy(row["ce"], row["ce_values"], meta["acquisition"],
                                                 meta["instrument_class"], models)
                    writer.writerow((key, row["alignment_id"], row["ms2_scan"], row["ce"],
                                     "" if ce is None else f"{ce:g}", name, note))
                    counts[note or name] = counts.get(note or name, 0) + 1
    print(json.dumps({"units": len(units) - len(failed), "failed": failed, "spectra": counts}, indent=1))


if __name__ == "__main__":
    main()
