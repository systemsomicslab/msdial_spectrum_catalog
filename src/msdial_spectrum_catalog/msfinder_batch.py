"""Run MS-FINDER alone (formula step) on the chunks of a batch plan, and read its formulas back.

    python -m msdial_spectrum_catalog.msfinder_batch plan --units <units.json> --list <list.tsv> --run <dir> \\
        --chunk-size 1000
    python -m msdial_spectrum_catalog.msfinder_batch run --run <dir> --msfinder <folder> --param <method file>
    python -m msdial_spectrum_catalog.msfinder_batch status --run <dir>

One run has one setup: the program, the method file, the structure database and the formula database are recorded by
sha256 with the first chunk, and a later call with another setup is refused. The formula score includes a database
score, so a run with another database is another run. The method file names the databases with `StructureDbFileName` and
`FormulaDbFileName`; without these keys the folder must hold one file of each kind. A console that knows the keys
reports the files it read, and a chunk fails when they are not the recorded ones.

A chunk is done when the console returned its success code, wrote one formula file per spectrum and a `Formula result`
table. Done chunks are skipped, so the same command resumes a stopped run. A file named STOP in the run folder stops it
before the next chunk. Input copies and `.fgt` files of a done chunk are removed; the `Formula result` table and the
log are kept.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from .msemblator_batch import (BELOW_NORMAL_PRIORITY_CLASS, EXIT_CHUNKS_FAILED, EXIT_STOPPED, _refuse_analysis_root,
                               acquire_lock, load_units, now, release_lock, wait_for_memory, write_json)
from .msemblator_driver import EXIT_OK, EXIT_REFUSED, sha256

CONSOLE = "MsfinderConsoleApp.exe"
CONSOLE_SUCCESS = 1   # `predict` ends with 1 when it finished; every other code is a failure
RECORD = "msfinder_run.json"
_NAME = re.compile(r"(?m)^NAME: (.+)$")
# setup key: method file key, files in Resources, line in the console's own `Databases-<number>.txt`
_DATABASES = {"structure_database": ("StructureDbFileName", "*StructureDB-*.esd", "Structure"),
              "formula_database": ("FormulaDbFileName", "*FormulaDB-*.efd", "Formula")}


def _setting(text: str, key: str) -> str:
    found = re.findall(rf"(?im)^[ \t]*{key}=(.*)$", text)
    return found[-1].strip() if found else ""


def _database(resources: Path, pattern: str, key: str, text: str) -> Path:
    files = sorted(path for path in resources.glob(pattern) if not path.stem.endswith("_bin"))
    name = _setting(text, key).lower()
    if name:
        files = [path for path in files if name in (path.name.lower(), path.stem.lower())]
    if len(files) != 1:
        raise SystemExit(f"{resources.parent.name}/Resources holds {len(files)} files {pattern}"
                         + (f" named {name}" if name else f"; name one with {key}"))
    return files[0]


def setup_of(msfinder: Path, param: Path) -> dict:
    text = param.read_text(encoding="utf-8", errors="replace")
    for key, value in (("FormulaFinder", "true"), ("StructureFinder", "false")):
        if not re.search(rf"(?im)^{key}={value}\s*$", text):
            raise SystemExit(f"{param.name}: a formula run needs {key}={value.capitalize()}")
    setup = {"console_sha256": sha256(msfinder / CONSOLE), "param_sha256": sha256(param)}
    for kind, (key, pattern, _) in _DATABASES.items():
        path = _database(msfinder / "Resources", pattern, key, text)
        setup |= {kind: path.name, f"{kind}_sha256": sha256(path)}
    return setup


def database_problem(tables: Path, param: Path, setup: dict) -> str | None:
    """Compare what the console says it read with the setup; a console without that report cannot take a name."""
    reports = sorted(tables.glob("Databases-*.txt"))
    if not reports:
        text = param.read_text(encoding="utf-8", errors="replace")
        named = [key for key, _, _ in _DATABASES.values() if _setting(text, key)]
        return f"the console does not know {named[0]}" if named else None
    read = {}
    for line in reports[-1].read_text(encoding="utf-8-sig").splitlines()[1:]:
        kind, _, checksum = (line.split("\t") + ["", ""])[:3]
        read[kind] = checksum.strip().lower()
    for kind, (_, _, label) in _DATABASES.items():
        if read.get(label) != setup[f"{kind}_sha256"]:
            return f"the console did not read {setup[kind]}"
    return None


def write_single_spectra(chunk: Path, folder: Path) -> int:
    """One file per spectrum, named by its NAME: the console reads one spectrum per file."""
    folder.mkdir(parents=True)
    count = 0
    for block in re.split(r"\n\s*\n", chunk.read_text(encoding="utf-8")):
        if not block.strip():
            continue
        name = _NAME.search(block).group(1).strip()
        with (folder / f"{name}.msp").open("x", encoding="utf-8", newline="\n") as handle:
            handle.write(block.strip("\n") + "\n\n")
        count += 1
    return count


def read_record(output: Path) -> dict | None:
    path = output / RECORD
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def run_chunk(run_dir: Path, chunk: dict, command: list[str], param: Path, setup: dict, timeout: float) -> dict:
    output = run_dir / chunk["output_dir"]
    if output.exists():
        shutil.rmtree(output)   # what an unfinished attempt of this run left
    source = run_dir / chunk["chunk"]
    if sha256(source) != chunk["chunk_sha256"]:
        raise SystemExit(f"{chunk['chunk_id']}: the input differs from the plan")
    spectra = output / "in"
    records = write_single_spectra(source, spectra)
    tables = output / "result"
    tables.mkdir()
    started, begin = now(), time.monotonic()
    options = {"creationflags": BELOW_NORMAL_PRIORITY_CLASS} if sys.platform == "win32" else {}
    reason = None
    with (output / "log.txt").open("wb") as log:
        process = subprocess.Popen([*command, "predict", "-i", str(spectra), "-o", str(tables), "-m", str(param)],
                                   stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, cwd=output,
                                   **options)
        try:
            exit_code = process.wait(timeout=timeout)
        except BaseException as error:
            process.kill()
            process.wait()
            if not isinstance(error, subprocess.TimeoutExpired):
                raise
            exit_code, reason = None, "timeout"
    results = sorted(tables.glob("Formula result-*.txt"))
    written = len(list(spectra.glob("*.fgt")))
    if reason is None and exit_code != CONSOLE_SUCCESS:
        reason = f"exit code {exit_code}"
    if reason is None and written != records:
        reason = f"{written} formula files for {records} spectra"
    if reason is None and len(results) != 1:
        reason = f"{len(results)} Formula result tables"
    if reason is None:
        reason = database_problem(tables, param, setup)
    record = {"chunk_id": chunk["chunk_id"], "input_sha256": chunk["chunk_sha256"], "ok": reason is None,
              "reason": reason, "exit_code": exit_code, "records": records, "formula_files": written,
              "setup": setup, "started_at": started, "finished_at": now(),
              "seconds": round(time.monotonic() - begin, 1)}
    if reason is None:
        record["formula_result"] = f"result/{results[0].name}"
        record["formula_result_sha256"] = sha256(results[0])
        shutil.rmtree(spectra)
    write_json(output / RECORD, record)
    return record


def run(run_dir: Path, msfinder: Path, param: Path, command: list[str] | None = None, limit: int | None = None,
        timeout: float = 6 * 3600, minimum_free_gb: float = 0.0, stop_after: int = 3) -> int:
    _refuse_analysis_root(run_dir)
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    setup = setup_of(msfinder, param)
    lock = msfinder / ".msfinder-batch.lock"   # one console per MS-FINDER folder
    acquired, holder = acquire_lock(lock, plan["run_id"])
    if not acquired:
        print(f"Refusing to start: {msfinder.name} is used by {holder}", file=sys.stderr)
        return EXIT_REFUSED
    try:
        recorded = run_dir / "setup.json"
        if recorded.exists():
            if json.loads(recorded.read_text(encoding="utf-8")) != setup:
                print("Refusing to start: the program, the method file or a database differs from the one this run was "
                      "started with", file=sys.stderr)
                return EXIT_REFUSED
        else:
            write_json(recorded, setup)
        ran = failed = consecutive = 0
        for chunk in plan["chunks"]:
            record = read_record(run_dir / chunk["output_dir"])
            if record and record["ok"] and record["input_sha256"] == chunk["chunk_sha256"]:
                continue
            if limit is not None and ran >= limit:
                print(f"stopped: --limit {limit}")
                return EXIT_STOPPED
            if (run_dir / "STOP").exists() or not wait_for_memory(minimum_free_gb, run_dir / "STOP"):
                print("stopped: STOP file")
                return EXIT_STOPPED
            record = run_chunk(run_dir, chunk, command or [str(msfinder / CONSOLE)], param, setup, timeout)
            ran += 1
            print(f"{now()} {chunk['chunk_id']} {'ok' if record['ok'] else record['reason']} "
                  f"{record['records']} spectra {record['seconds']} s", flush=True)
            failed += not record["ok"]
            consecutive = 0 if record["ok"] else consecutive + 1
            if consecutive >= stop_after:
                print(f"stopped: {consecutive} chunks failed in a row")
                return EXIT_STOPPED
        print("completed" if not failed else f"finished with {failed} failed chunks")
        return EXIT_CHUNKS_FAILED if failed else EXIT_OK
    finally:
        release_lock(lock)


def status(run_dir: Path) -> dict:
    plan = json.loads((run_dir / "plan.json").read_text(encoding="utf-8"))
    rows = [(chunk, read_record(run_dir / chunk["output_dir"])) for chunk in plan["chunks"]]
    done = [(chunk, record) for chunk, record in rows if record and record["ok"]]
    seconds, spectra = sum(r["seconds"] for _, r in done), sum(c["records"] for c, _ in done)
    return {"run_id": plan["run_id"], "chunks": len(rows), "done": len(done),
            "spectra": sum(chunk["records"] for chunk, _ in rows), "spectra_done": spectra,
            "seconds_per_spectrum": round(seconds / spectra, 3) if spectra else None,
            "failed": {chunk["chunk_id"]: record["reason"] for chunk, record in rows if record and not record["ok"]}}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="msfinder_batch", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    plan_parser = commands.add_parser("plan", help="Export the listed spectra in chunks; write plan.json")
    plan_parser.add_argument("--units", required=True, type=Path, help="JSON list of units, or a dev-set file")
    plan_parser.add_argument("--list", required=True, type=Path, help="TSV: unit_key, alignment_id, group")
    plan_parser.add_argument("--run", required=True, type=Path)
    plan_parser.add_argument("--chunk-size", type=int, default=1000)
    run_parser = commands.add_parser("run", help="Run every pending chunk, one at a time")
    run_parser.add_argument("--run", required=True, type=Path)
    run_parser.add_argument("--msfinder", required=True, type=Path, help="Folder of the console and its databases")
    run_parser.add_argument("--param", required=True, type=Path)
    run_parser.add_argument("--limit", type=int)
    run_parser.add_argument("--chunk-timeout", type=float, default=6 * 3600)
    run_parser.add_argument("--min-free-gb", type=float, default=0.0,
                            help="Wait before a chunk while less memory than this is free")
    status_parser = commands.add_parser("status")
    status_parser.add_argument("--run", required=True, type=Path)
    args = parser.parse_args(argv)
    if args.command == "plan":
        from .spectrum_list import make_list_plan
        units, sources = load_units(args.units, [])
        plan = make_list_plan(units, args.list, args.run, args.run.name, args.chunk_size, sources=sources)
        print(json.dumps(plan["totals"], indent=2))
        return 0
    if args.command == "status":
        print(json.dumps(status(args.run), indent=2))
        return 0
    return run(args.run.resolve(), args.msfinder.resolve(), args.param.resolve(), limit=args.limit,
               timeout=args.chunk_timeout, minimum_free_gb=args.min_free_gb)


if __name__ == "__main__":
    raise SystemExit(main())
