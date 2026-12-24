"""Export a chosen list of representative spectra, from any number of units, as one batch plan.

`msemblator_batch.make_plan` exports whole units. Here a list names the spectra: a TSV with the columns `unit_key`,
`alignment_id` and `group`. Every group becomes chunks of at most N spectra, one ion mode per chunk, because the tools
were only ever run on single-polarity input. Within a group and ion mode the order is a hash of the spectrum's key,
so heavy spectra spread over the chunks and the same list always gives the same chunks.

The plan has the layout of `make_plan`, so the msemblator runner takes it as it is; `msfinder_batch` runs it with
MS-FINDER alone. The library identity of a listed spectrum is never written into the MSP. It goes to the manifest only,
which is then named `.local-vs21.tsv`.
"""

from __future__ import annotations

import csv
from dataclasses import asdict
from pathlib import Path

from .msemblator_batch import PLAN_SCHEMA, _refuse_analysis_root, now, write_json
from .msemblator_driver import git_commit, sha256
from .msemblator_export import (ExportedSpectrum, _UNSAFE_NAME, _sampling_rank, cleanup_rule, select_spectra,
                                write_msp)

LIST_COLUMNS = ("unit_key", "alignment_id", "group")


def read_list(path: Path) -> dict[tuple[str, int], str]:
    """{(unit_key, alignment_id): group}. A spectrum may be listed once only."""
    picks: dict[tuple[str, int], str] = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not set(LIST_COLUMNS) <= set(reader.fieldnames or ()):
            raise ValueError(f"{path.name}: the columns are {', '.join(LIST_COLUMNS)}")
        for row in reader:
            key = (row["unit_key"], int(row["alignment_id"]))
            group = row["group"]
            if not group or _UNSAFE_NAME.search(group):
                raise ValueError(f"{path.name}: group names use letters, digits, '.', '_' and '-', not {group!r}")
            if key in picks:
                raise ValueError(f"{path.name}: {key[0]} {key[1]} is listed twice")
            picks[key] = group
    if not picks:
        raise ValueError(f"{path.name}: no spectra")
    return picks


def _mode(text: str) -> str:
    return {"p": "pos", "n": "neg"}.get(text.strip().lower()[:1], "unknown")


def make_list_plan(units: list[dict], list_path: Path, run_dir: Path, run_id: str, chunk_size: int,
                   chunk_size_origin: str = "given", sources: dict | None = None) -> dict:
    _refuse_analysis_root(run_dir)
    if (run_dir / "plan.json").exists():
        raise SystemExit(f"{run_dir / 'plan.json'} exists; a plan is written once")
    if chunk_size < 1:
        raise SystemExit("--chunk-size must be positive")
    picks = read_list(list_path)
    outputs = {unit["unit_key"]: Path(unit["output_dir"]) for unit in units}
    wanted: dict[str, set[int]] = {}
    for unit_key, alignment_id in picks:
        wanted.setdefault(unit_key, set()).add(alignment_id)
    unknown = sorted(set(wanted) - set(outputs))
    if unknown:
        raise SystemExit(f"the list names units that are not given: {', '.join(unknown[:5])} ({len(unknown)})")
    bins: dict[tuple[str, str], list[tuple[ExportedSpectrum, list]]] = {}
    unit_sources = {}
    for unit_key in sorted(wanted):
        spectra, summary = select_spectra(outputs[unit_key], unit_key, alignment_ids=wanted[unit_key])
        missing = wanted[unit_key] - {spectrum.alignment_id for spectrum, _ in spectra}
        if missing:
            raise SystemExit(f"{unit_key}: {len(missing)} listed spectra cannot be exported (no such spectrum, an "
                             f"isotope, or too few peaks), for example {min(missing)}")
        unit_sources[unit_key] = {"alignment_stem": summary["alignment_stem"], "sources": summary["sources"]}
        for item in spectra:
            group = picks[unit_key, item[0].alignment_id]
            bins.setdefault((group, _mode(item[0].ion_mode)), []).append(item)
    order = {group: position for position, group in enumerate(dict.fromkeys(picks.values()))}
    exports, chunks = [], []
    for group, mode in sorted(bins, key=lambda key: (order[key[0]], key[1])):
        spectra = sorted(bins[group, mode], key=lambda item: (_sampling_rank(item[0].unit_id, item[0].alignment_id),
                                                              item[0].name))
        name = f"{group}-{mode}"
        folder = run_dir / "input" / name
        folder.mkdir(parents=True, exist_ok=True)
        local = ".local-vs21" if any(spectrum.reference_formula for spectrum, _ in spectra) else ""
        manifest = f"input/{name}/{name}_list_manifest{local}.tsv"
        with (run_dir / manifest).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, list(ExportedSpectrum.__dataclass_fields__), delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(asdict(spectrum) for spectrum, _ in spectra)
        whole = folder / f"{name}_list.msp"
        write_msp(whole, spectra)
        tiers: dict[str, int] = {}
        for spectrum, _ in spectra:
            tiers[spectrum.tier] = tiers.get(spectrum.tier, 0) + 1
        entry = {"unit_key": name, "selection": "list", "msp": f"input/{name}/{whole.name}",
                 "source_msp_sha256": sha256(whole), "manifest": manifest, "records": len(spectra),
                 "representative_spectra_by_tier": tiers, "counts": {"selected": len(spectra)}, "peak_cleanup": {},
                 "chunks": []}
        for index in range(0, len(spectra), chunk_size):
            number = index // chunk_size
            part = spectra[index:index + chunk_size]
            path = folder / f"{name}_list_c{number:03d}.msp"
            write_msp(path, part)
            chunk = {"chunk_id": f"{name}/list/c{number:03d}", "unit_key": name, "selection": "list",
                     "unit_keys": sorted({spectrum.unit_id for spectrum, _ in part}),
                     "chunk": f"input/{name}/{path.name}", "chunk_sha256": sha256(path), "records": len(part),
                     "manifest": manifest, "output_dir": f"units/{name}/list/c{number:03d}", "order": len(chunks)}
            entry["chunks"].append(chunk["chunk_id"])
            chunks.append(chunk)
        exports.append(entry)
    plan = {
        "schema": PLAN_SCHEMA, "run_id": run_id, "created_at": now(),
        "catalog_commit": git_commit(Path(__file__).resolve().parent),
        "chunk_size": chunk_size, "chunk_size_origin": chunk_size_origin, "selections": ["list"],
        "max_spectra": None, "peak_cleanup": cleanup_rule(None),
        "sources": {**(sources or {}), "list": {"file": list_path.name, "sha256": sha256(list_path)}},
        "units": [{**unit, **unit_sources[unit["unit_key"]]} for unit in units if unit["unit_key"] in wanted],
        "exports": exports, "chunks": chunks,
        "totals": {"units": len(wanted), "chunks": len(chunks), "records_by_selection": {"list": len(picks)},
                   "representative_spectra_by_tier": {}},
    }
    write_json(run_dir / "plan.json", plan)
    return plan
