from __future__ import annotations

import argparse
import json
from dataclasses import asdict

from .ambiguity import ClassDefinition, ambiguity_class_for, compute_ambiguity_classes
from .annotation import list_assertions, load_assertion, validate_annotations
from .ingest import ingest_run
from .reference_library import LIBRARY_KINDS, ingest_reference_library
from .storage import connect, initialize
from .validate import load_spectrum, validate_run
from .vocabulary import (
    CLAIM_AXIS,
    DEFAULT_VOCABULARY,
    EVIDENCE_AXIS,
    NotationError,
    available_versions,
    emit_notation,
    load_vocabulary,
    parse_notation,
    parse_notation_any,
)


def _report_dict(report):
    return {
        "run_id": report.run_id,
        "valid": report.valid,
        "samples": report.samples,
        "features": report.features,
        "spectra": report.spectra,
        "alignments": report.alignments,
        "alignment_members": report.alignment_members,
        "granularity": report.granularity,
        "representative_spectra_nonempty": report.representative_spectra_nonempty,
        "db_bytes_after": report.db_bytes_after,
        "errors": report.errors,
        "warnings": report.warnings,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="MS-DIAL spectrum provenance catalog")
    subparsers = parser.add_subparsers(dest="command", required=True)
    from .foundation_cli import add_ingest_options, add_parsers, dispatch
    add_parsers(subparsers)
    devset_parser = subparsers.add_parser("devset", help="Build a read-only campaign selection")
    devset_sub = devset_parser.add_subparsers(dest="devset_command", required=True)
    build_parser = devset_sub.add_parser("build")
    build_parser.add_argument("--campaigns-root", required=True)
    build_parser.add_argument("--campaign", action="append", required=True)
    build_parser.add_argument("--exclude", action="append", default=[])
    build_parser.add_argument("--snapshot", action="store_true")
    build_parser.add_argument("--name")
    build_parser.add_argument("--out", required=True)
    build_parser.add_argument("--force-new-date", action="store_true")
    init_parser = subparsers.add_parser("init", help="Initialize a catalog database")
    init_parser.add_argument("database")

    ingest_parser = subparsers.add_parser("ingest-run", help="Register one MS-DIAL output directory")
    ingest_parser.add_argument("database")
    ingest_parser.add_argument("run_directory")
    ingest_parser.add_argument("--repository", required=True)
    ingest_parser.add_argument("--accession", required=True)
    ingest_parser.add_argument("--analysis-unit", required=True)
    ingest_parser.add_argument("--study-title")
    ingest_parser.add_argument("--separation-type")
    ingest_parser.add_argument("--ion-mode")
    ingest_parser.add_argument("--acquisition-type")
    ingest_parser.add_argument("--msdial-version")
    ingest_parser.add_argument("--interactive-version")
    ingest_parser.add_argument("--analysis-files", help="analysis_files.csv used by MS-DIAL")
    ingest_parser.add_argument("--parameter-file", help="MS-DIAL method/parameter file used by the run")
    ingest_parser.add_argument("--unit-dir")
    add_ingest_options(ingest_parser)

    show_parser = subparsers.add_parser("show-run", help="Show registered run counts")
    show_parser.add_argument("database")
    show_parser.add_argument("run_id")

    validate_parser = subparsers.add_parser("validate-run", help="Validate stored provenance links")
    validate_parser.add_argument("database")
    validate_parser.add_argument("run_id")

    spectrum_parser = subparsers.add_parser("show-spectrum", help="Show one spectrum and its peak payload")
    spectrum_parser.add_argument("database")
    spectrum_parser.add_argument("spectrum_id")

    annotations_parser = subparsers.add_parser(
        "show-annotations", help="Summarize MS-DIAL's own annotation results for one run"
    )
    annotations_parser.add_argument("database")
    annotations_parser.add_argument("run_id")

    assess_parser = subparsers.add_parser(
        "assess-candidates",
        help="Decide why each candidate set holds more than one entry, and what that permits",
    )
    assess_parser.add_argument("database")
    assess_parser.add_argument("run_id")
    assess_parser.add_argument("--definition-label", default="candidate-ambiguity-v1")
    assess_parser.add_argument("--mass-separation-mda", type=float, default=1.0)
    assess_parser.add_argument("--discrimination-margin", type=float, default=0.01)

    candidates_parser = subparsers.add_parser(
        "show-candidates",
        help="Report how often MS-DIAL kept more than one candidate, and list one alignment feature's set",
    )
    candidates_parser.add_argument("database")
    candidates_parser.add_argument("run_id")
    candidates_parser.add_argument(
        "--alignment-feature",
        default=None,
        help="List this alignment feature's candidates instead of summarizing the run",
    )

    validate_annotations_parser = subparsers.add_parser(
        "validate-annotations", help="Validate Level-3 annotation claims, candidates and evidence"
    )
    validate_annotations_parser.add_argument("database")
    validate_annotations_parser.add_argument("run_id")

    assertion_parser = subparsers.add_parser(
        "show-assertion", help="Show one annotation claim with its candidates and evidence"
    )
    assertion_parser.add_argument("database")
    assertion_parser.add_argument("assertion_id")

    assertions_parser = subparsers.add_parser("list-assertions", help="List annotation claims")
    assertions_parser.add_argument("database")
    assertions_parser.add_argument("--run-id")
    assertions_parser.add_argument("--alignment-feature-id")
    assertions_parser.add_argument("--spectrum-id")

    vocabulary_parser = subparsers.add_parser(
        "vocabulary", help="Show a controlled-vocabulary version, or list the available versions"
    )
    vocabulary_parser.add_argument("version", nargs="?")

    notation_parser = subparsers.add_parser(
        "notation", help="Parse an annotation notation such as L3-SC[FM,DF,MN,CO]"
    )
    notation_parser.add_argument("notation")
    notation_parser.add_argument(
        "--vocabulary",
        help=(
            "Vocabulary version. Omit to report every version under which the notation resolves, "
            "which is how a re-bound token such as CP is disambiguated."
        ),
    )
    notation_parser.add_argument("--mode", default="strict", choices=("strict", "permissive", "quarantine"))

    library_parser = subparsers.add_parser(
        "ingest-reference-library",
        help="Register a reference or in-silico MSP library and build skeleton consensus spectra",
    )
    library_parser.add_argument("database")
    library_parser.add_argument("msp_path")
    library_parser.add_argument("--library-name", required=True)
    library_parser.add_argument("--library-version")
    library_parser.add_argument("--kind", default=LIBRARY_KINDS[0], choices=LIBRARY_KINDS)
    library_parser.add_argument("--source-uri")
    library_parser.add_argument("--license")
    library_parser.add_argument("--limit", type=int, help="Cap in-scope records, for a bounded pre-test")
    library_parser.add_argument(
        "--precursor-mz-range",
        nargs=2,
        type=float,
        metavar=("BEGIN", "END"),
        help="Restrict ingestion to a precursor m/z window, for a bounded pre-test",
    )
    library_parser.add_argument("--no-consensus", action="store_true")

    ambiguity_parser = subparsers.add_parser(
        "compute-ambiguity",
        help="Group reference spectra that cannot be told apart, so an annotation can say 'A or B'",
    )
    ambiguity_parser.add_argument("database")
    ambiguity_parser.add_argument("--definition-id", default=ClassDefinition().definition_id)
    ambiguity_parser.add_argument(
        "--weighted-cosine",
        type=float,
        default=ClassDefinition().weighted_cosine_threshold,
        help="Threshold on the symmetric weighted cosine. A convention, not a measurement.",
    )
    ambiguity_parser.add_argument(
        "--entropy", type=float, default=ClassDefinition().entropy_similarity_threshold
    )
    ambiguity_parser.add_argument(
        "--tolerance", type=float, default=ClassDefinition().mz_tolerance_da
    )
    ambiguity_parser.add_argument("--library-id", action="append", dest="library_ids")
    ambiguity_parser.add_argument(
        "--allow-condition-mismatch",
        action="store_true",
        help="Compare across instrument classes and collision-energy bins. Weakens every class it "
             "produces, because an ambiguity class only holds under a stated condition.",
    )

    show_ambiguity_parser = subparsers.add_parser(
        "show-ambiguity", help="Show the ambiguity class anchored on one reference spectrum"
    )
    show_ambiguity_parser.add_argument("database")
    show_ambiguity_parser.add_argument("reference_spectrum_id")

    msemblator_parser = subparsers.add_parser(
        "msemblator-export", help="Write one unit's selected representative MS/MS as MS-Emblator input"
    )
    msemblator_parser.add_argument("output_directory", help="The unit's MS-DIAL output directory")
    msemblator_parser.add_argument("destination")
    msemblator_parser.add_argument("--unit-id", required=True)
    msemblator_parser.add_argument("--selection", choices=("unresolved", "benchmark"), default="unresolved")
    msemblator_parser.add_argument("--max-spectra", type=int)

    l3si_parser = subparsers.add_parser(
        "l3si-tag", help="Attach L3-SI V1 substructure tags to every representative MS/MS of the given units")
    l3si_parser.add_argument("--rules", required=True, help="The local L3-SI rule file (JSON)")
    l3si_parser.add_argument("--out", required=True, help="Run directory (never under the analysis root)")
    l3si_parser.add_argument("--devset", help="A dev-set or campaign selection file, or a JSON list of units with "
                                              "unit_key and workspace (or output_dir)")
    l3si_parser.add_argument("--units", nargs="*", default=[], help="<unit_key>=<MS-DIAL output dir> pairs")
    l3si_parser.add_argument("--only", nargs="*", default=[], help="Restrict to these unit keys")
    l3si_parser.add_argument("--msemblator-run", nargs="*", default=[],
                             help="msemblator batch run directories whose MS-FINDER lists gate formula tags")
    l3si_parser.add_argument("--msfinder-run", nargs="*", default=[],
                             help="msfinder_batch run directories (MS-FINDER alone) whose lists gate formula tags")
    l3si_parser.add_argument("--workers", type=int, default=1,
                             help="Processes; each reads one unit at a time (1..8)")
    l3si_parser.add_argument("--skip-done", action="store_true",
                             help="Leave out units already tagged into --out from the same files and rule file; "
                                  "not with formula runs, whose formulas may be new")
    l3si_annotate = subparsers.add_parser(
        "l3si-annotate", help="Write every L3-SI V2 tag of the given units with its measured error rates and grade")
    l3si_annotate.add_argument("--rules", required=True, help="The local V2 rule file (JSON)")
    l3si_annotate.add_argument("--rates", required=True, help="Table of error rates measured with this rule file")
    l3si_annotate.add_argument("--ce", help="Collision energy of each representative spectrum (tools/ws8_l3si/"
                               "spectrum_ce.py); a spectrum without one never gets the name L3-SI")
    l3si_annotate.add_argument("--out", required=True, help="Run directory (never under the analysis root)")
    l3si_annotate.add_argument("--devset", help="As for l3si-tag; without units only the rates and grades are redone")
    l3si_annotate.add_argument("--units", nargs="*", default=[], help="<unit_key>=<MS-DIAL output dir> pairs")
    l3si_annotate.add_argument("--only", nargs="*", default=[], help="Restrict to these unit keys")
    l3si_annotate.add_argument("--msemblator-run", nargs="*", default=[])
    l3si_annotate.add_argument("--msfinder-run", nargs="*", default=[])
    l3si_annotate.add_argument("--workers", type=int, default=1, help="1..8")
    l3si_annotate.add_argument("--skip-done", action="store_true", help="As for l3si-tag")
    l3si_select = subparsers.add_parser(
        "l3si-select", help="List the unidentified spectra that could carry a formula-gated tag, for msfinder_batch")
    l3si_select.add_argument("--rules", required=True)
    l3si_select.add_argument("--devset", required=True, help="As for l3si-tag")
    l3si_select.add_argument("--out", required=True, help="The list to write (TSV)")
    l3si_select.add_argument("--exclude-units", help="Text file with one unit key per line")
    l3si_select.add_argument("--max-mz", type=float, default=650.0)
    l3si_select.add_argument("--group", default="l3si")
    l3si_select.add_argument("--workers", type=int, default=1)
    l3si_finalize = subparsers.add_parser(
        "l3si-finalize", help="Re-run the FDR estimate and emission decision of an L3-SI run")
    l3si_finalize.add_argument("--rules", required=True)
    l3si_finalize.add_argument("--out", required=True)

    args = parser.parse_args(argv)
    foundation_result = dispatch(args)
    if foundation_result is not None:
        return foundation_result
    if args.command == "devset":
        from .devset import build_devset
        import sys
        exclusions = {}
        for item in args.exclude:
            key, separator, reason = item.partition("=")
            if not separator or not key or not reason:
                parser.error("--exclude requires UNIT_KEY=REASON")
            exclusions[key] = reason
        result = build_devset(args.campaigns_root, args.campaign, args.out,
                              exclusions=exclusions, snapshot=args.snapshot, name=args.name,
                              force_new_date=args.force_new_date,
                              command=list(sys.argv[1:] if argv is None else argv))
        print(json.dumps({k: result[k] for k in ("name", "content_sha256", "totals", "campaigns")},
                         indent=2))
        return 0
    if args.command == "msemblator-export":
        from pathlib import Path

        from .msemblator_export import export_unit

        summary = export_unit(Path(args.output_directory), args.unit_id, Path(args.destination),
                              args.selection, args.max_spectra)
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        return 0
    if args.command == "l3si-select":
        from pathlib import Path

        from .devset import refuse_analysis_output
        from .l3si.select import select
        from .msemblator_batch import load_units

        out = Path(args.out)
        try:
            refuse_analysis_output(out)
        except ValueError as error:
            parser.error(str(error))
        if not 1 <= args.workers <= 8:
            parser.error("--workers is 1..8")
        units, _ = load_units(Path(args.devset), [])
        left_out = set(Path(args.exclude_units).read_text(encoding="utf-8").split()) if args.exclude_units else set()
        units = [unit for unit in units if unit["unit_key"] not in left_out]
        summary = select(Path(args.rules), units, out, args.max_mz, args.group, args.workers)
        print(json.dumps({key: summary[key] for key in ("units", "units_failed", "listed", "totals")}, indent=2))
        return 1 if summary["units_failed"] else 0
    if args.command == "l3si-annotate":
        import sys
        from pathlib import Path

        from .devset import refuse_analysis_output
        from .l3si.annotate import ANNOTATOR_VERSION, Rates, annotate, finalize, require_v2
        from .l3si.rules import load_rules
        from .l3si.run import split_done, write_run_record
        from .msemblator_batch import load_units

        out, rules_path, rates_path = Path(args.out), Path(args.rules), Path(args.rates)
        runs, alone = [Path(run) for run in args.msemblator_run], [Path(run) for run in args.msfinder_run]
        missing = [str(run) for run in runs if not run.is_dir()]
        missing += [str(run) for run in alone if not (run / "setup.json").is_file()]
        try:
            refuse_analysis_output(out)
            if missing:
                raise ValueError(f"not a run directory with formulas: {', '.join(missing)}")
            if not 1 <= args.workers <= 8:
                raise ValueError("--workers is 1..8")
            if args.skip_done and (runs or alone):
                raise ValueError("--skip-done does not see new formulas; tag without it when formula runs are given")
            rules = load_rules(rules_path)
            require_v2(rules)
            if args.ce and not Path(args.ce).is_file():
                raise ValueError(f"no such table of collision energies: {args.ce}")
            Rates(rates_path, rules)   # refuse a foreign table before the long pass
            if args.devset or args.units:
                units, _ = load_units(Path(args.devset) if args.devset else None, args.units)
                unknown = set(args.only) - {unit["unit_key"] for unit in units}
                if unknown:
                    raise ValueError(f"--only names units that are not listed: {', '.join(sorted(unknown))}")
                units = [unit for unit in units if not args.only or unit["unit_key"] in args.only]
                out.mkdir(parents=True, exist_ok=True)
                if args.skip_done:
                    units, done = split_done(rules_path, units, out, ANNOTATOR_VERSION)
                    print(f"{len(done)} units already tagged, {len(units)} to tag", file=sys.stderr)
                write_run_record(out, rules_path, units, runs, list(sys.argv[1:] if argv is None else argv),
                                 devset=Path(args.devset) if args.devset else None, msfinder_runs=alone,
                                 tool="l3si-v2")
                for result in annotate(rules_path, units, runs, alone, out, args.workers):
                    if result["status"] != "ok":
                        print(f"skipped {result['unit_key']}: {result['reason']}", file=sys.stderr)
            summary = finalize(rules_path, rates_path, out, Path(args.ce) if args.ce else None)
        except (FileNotFoundError, ValueError) as error:
            parser.error(str(error))
        print(json.dumps({key: summary[key] for key in ("rules_version", "rules_sha256", "rates_sha256", "totals")},
                         indent=2))
        return 0
    if args.command in ("l3si-tag", "l3si-finalize"):
        import sys
        from pathlib import Path

        from .devset import refuse_analysis_output
        from .l3si.run import run_pass1, run_pass2, split_done, write_run_record

        out = Path(args.out)
        try:
            refuse_analysis_output(out)
        except ValueError as error:
            parser.error(str(error))
        if args.command == "l3si-tag":
            from .msemblator_batch import load_units

            if not 1 <= args.workers <= 8:
                parser.error("--workers is 1..8")
            units, _ = load_units(Path(args.devset) if args.devset else None, args.units)
            if args.only:
                unknown = set(args.only) - {unit["unit_key"] for unit in units}
                if unknown:
                    parser.error(f"--only names units that are not listed: {', '.join(sorted(unknown))}")
                units = [unit for unit in units if unit["unit_key"] in set(args.only)]
            if not units:
                parser.error("no units selected")
            if args.skip_done and (args.msemblator_run or args.msfinder_run):
                parser.error("--skip-done does not see new formulas; tag without it when formula runs are given")
            runs = [Path(run) for run in args.msemblator_run]
            alone = [Path(run) for run in args.msfinder_run]
            missing = [str(run) for run in runs if not run.is_dir()]
            missing += [str(run) for run in alone if not (run / "setup.json").is_file()]
            if missing:
                parser.error(f"not a run directory with formulas: {', '.join(missing)}")
            out.mkdir(parents=True, exist_ok=True)
            if args.skip_done:
                units, done = split_done(Path(args.rules), units, out)
                print(f"{len(done)} units already tagged, {len(units)} to tag", file=sys.stderr)
            try:
                write_run_record(out, Path(args.rules), units, runs,
                                 list(sys.argv[1:] if argv is None else argv),
                                 devset=Path(args.devset) if args.devset else None, msfinder_runs=alone)
            except ValueError as error:
                parser.error(str(error))
            for result in run_pass1(Path(args.rules), units, runs, out, workers=args.workers,
                                    msfinder_runs=alone):
                if result["status"] != "ok":
                    print(f"skipped {result['unit_key']}: {result['reason']}", file=sys.stderr)
        try:
            summary = run_pass2(Path(args.rules), out)
        except (FileNotFoundError, ValueError) as error:
            parser.error(str(error))
        print(json.dumps(summary["totals"], indent=2))
        return 0
    if args.command == "init":
        initialize(args.database)
        print(args.database)
        return 0
    if args.command == "ingest-run":
        if args.unit_dir:
            from .linkage import ingest_unit
            from pathlib import Path
            if Path(args.run_directory).resolve() != (Path(args.unit_dir) / "output").resolve():
                parser.error("run directory disagrees with unit output")
            report = ingest_unit(args.database, args.unit_dir, granularity=args.granularity,
                                 members=not args.no_members, mztab=args.mztab,
                                 expected={"repository": args.repository, "accession": args.accession,
                                           "analysis_unit_id": args.analysis_unit,
                                           "title": args.study_title, "separation": args.separation_type,
                                           "ion_mode": args.ion_mode, "acquisition_mode": args.acquisition_type,
                                           "msdial_console_version": args.msdial_version,
                                           "msdial_interactive_version": args.interactive_version})
            print(json.dumps(asdict(report), indent=2))
            return 0 if report.valid else 2
        report = ingest_run(
            args.database, args.run_directory, args.repository, args.accession, args.analysis_unit,
            study_title=args.study_title, separation_type=args.separation_type, ion_mode=args.ion_mode,
            acquisition_type=args.acquisition_type, msdial_version=args.msdial_version,
            interactive_version=args.interactive_version,
            analysis_files_csv=args.analysis_files, parameter_file=args.parameter_file,
            granularity=args.granularity, members=not args.no_members, mztab=args.mztab,
        )
        print(json.dumps(_report_dict(report), ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "validate-run":
        report = validate_run(args.database, args.run_id)
        print(json.dumps({
            "run_id": report.run_id,
            "valid": report.valid,
            "counts": report.counts,
            "errors": report.errors,
            "warnings": report.warnings,
        }, ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "show-spectrum":
        spectrum = load_spectrum(args.database, args.spectrum_id)
        if spectrum is None:
            return 1
        print(json.dumps(spectrum, ensure_ascii=False, indent=2))
        return 0
    if args.command == "ingest-reference-library":
        report = ingest_reference_library(
            args.database,
            args.msp_path,
            library_name=args.library_name,
            library_version=args.library_version,
            library_kind=args.kind,
            source_uri=args.source_uri,
            license=args.license,
            consensus=not args.no_consensus,
            limit=args.limit,
            precursor_mz_range=tuple(args.precursor_mz_range) if args.precursor_mz_range else None,
        )
        print(json.dumps({
            "library_id": report.library_id,
            "valid": report.valid,
            "records_read": report.records_read,
            "records_skipped": report.records_skipped,
            "consensus_spectra": report.consensus_spectra,
            "blobs_written": report.blobs_written,
            "errors": report.errors,
            "warnings": report.warnings,
        }, ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "compute-ambiguity":
        definition = ClassDefinition(
            definition_id=args.definition_id,
            weighted_cosine_threshold=args.weighted_cosine,
            entropy_similarity_threshold=args.entropy,
            mz_tolerance_da=args.tolerance,
            require_condition_match=not args.allow_condition_mismatch,
        )
        report = compute_ambiguity_classes(
            args.database, definition=definition, library_ids=args.library_ids
        )
        print(json.dumps({
            "definition_id": report.definition_id,
            "valid": report.valid,
            "definition": definition.as_rules(),
            "blocks": report.blocks,
            "pairs_compared": report.pairs_compared,
            "pairs_insufficient_evidence": report.pairs_insufficient_evidence,
            "pairs_condition_mismatch": report.pairs_condition_mismatch,
            "pairs_isobaric_not_isomeric": report.pairs_isobaric_not_isomeric,
            "edges": report.edges,
            "classes": report.classes,
            "singletons": report.singletons,
            "errors": report.errors,
            "warnings": report.warnings,
        }, ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "show-ambiguity":
        ambiguity_class = ambiguity_class_for(args.database, args.reference_spectrum_id)
        if ambiguity_class is None:
            return 1
        print(json.dumps(ambiguity_class, ensure_ascii=False, indent=2))
        return 0
    if args.command == "validate-annotations":
        report = validate_annotations(args.database, args.run_id)
        print(json.dumps({
            "run_id": report.run_id,
            "valid": report.valid,
            "assertions": report.assertions,
            "candidates": report.candidates,
            "evidence": report.evidence,
            "errors": report.errors,
            "warnings": report.warnings,
        }, ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "show-assertion":
        assertion = load_assertion(args.database, args.assertion_id)
        if assertion is None:
            return 1
        print(json.dumps(assertion, ensure_ascii=False, indent=2))
        return 0
    if args.command == "list-assertions":
        assertions = list_assertions(
            args.database,
            run_id=args.run_id,
            alignment_feature_id=args.alignment_feature_id,
            spectrum_id=args.spectrum_id,
        )
        print(json.dumps(assertions, ensure_ascii=False, indent=2))
        return 0
    if args.command == "vocabulary":
        if args.version is None:
            print(json.dumps({
                "default": DEFAULT_VOCABULARY,
                "available": list(available_versions()),
            }, ensure_ascii=False, indent=2))
            return 0
        try:
            vocabulary = load_vocabulary(args.version)
        except (KeyError, ValueError) as error:
            print(json.dumps({"error": str(error)}, ensure_ascii=False, indent=2))
            return 1
        print(json.dumps({
            "vocabulary_id": vocabulary.vocabulary_id,
            "version": vocabulary.version,
            "status": vocabulary.status,
            "provenance": vocabulary.provenance,
            "axes": {
                axis: [
                    {"token": term.token, "concept_id": term.concept_id,
                     "label": term.label, "status": term.status}
                    for term in terms
                ]
                for axis, terms in vocabulary.axes.items()
            },
            "open_issues": list(vocabulary.open_issues),
        }, ensure_ascii=False, indent=2))
        return 0
    if args.command == "notation":
        if args.vocabulary:
            try:
                reading = parse_notation(args.notation, args.vocabulary, mode=args.mode)
            except NotationError as error:
                print(json.dumps({"error": str(error)}, ensure_ascii=False, indent=2))
                return 2
            readings = (reading,)
        else:
            try:
                readings = parse_notation_any(args.notation, mode=args.mode)
            except NotationError as error:
                print(json.dumps({"error": str(error)}, ensure_ascii=False, indent=2))
                return 2
        if not readings:
            print(json.dumps({
                "notation": args.notation,
                "readings": [],
                "note": "No registered vocabulary version resolves every token in this notation.",
            }, ensure_ascii=False, indent=2))
            return 2
        print(json.dumps({
            "notation": args.notation,
            "readings": [
                {
                    "vocab_version": reading.vocab_version,
                    "level": reading.level,
                    "claim_concept_ids": list(reading.claim_concept_ids),
                    "claim_labels": [
                        term.label
                        for concept in reading.claim_concept_ids
                        if (term := load_vocabulary(reading.vocab_version).by_concept(CLAIM_AXIS, concept))
                    ],
                    "evidence_concept_ids": list(reading.evidence_concept_ids),
                    "evidence_labels": [
                        term.label
                        for concept in reading.evidence_concept_ids
                        if (term := load_vocabulary(reading.vocab_version).by_concept(EVIDENCE_AXIS, concept))
                    ],
                    "unknown_tokens": list(reading.unknown_tokens),
                    "unresolved": reading.unresolved,
                    "canonical": emit_notation(reading),
                }
                for reading in readings
            ],
        }, ensure_ascii=False, indent=2))
        return 0
    if args.command == "assess-candidates":
        from .candidate_ambiguity import AssessmentDefinition, assess_run_candidates

        report = assess_run_candidates(
            args.database,
            args.run_id,
            definition=AssessmentDefinition(
                label=args.definition_label,
                mass_separation_mda=args.mass_separation_mda,
                discrimination_margin=args.discrimination_margin,
            ),
        )
        print(json.dumps({
            "run_id": args.run_id,
            "definition_label": report.definition_label,
            "valid": report.valid,
            "subjects": report.subjects,
            "states": report.states,
            "errors": report.errors,
            "warnings": report.warnings,
        }, ensure_ascii=False, indent=2))
        return 0 if report.valid else 2
    if args.command == "show-candidates":
        with connect(args.database) as connection:
            if args.alignment_feature:
                rows = connection.execute(
                    """SELECT candidate_rank, candidate_count, is_representative, name,
                        candidate_is_named, database_id, library_id, formula, inchikey,
                        is_reference_matched, is_annotation_suggested,
                        is_spectrum_comparison_performed, total_score,
                        simple_dot_product, weighted_dot_product, reverse_dot_product,
                        matched_peaks_count, matched_peaks_percentage
                        FROM msdial_annotation_candidate
                        WHERE run_id = ? AND subject_id = ?
                        ORDER BY candidate_rank""",
                    (args.run_id, args.alignment_feature),
                ).fetchall()
                if not rows:
                    return 1
                print(json.dumps({
                    "run_id": args.run_id,
                    "alignment_feature_id": args.alignment_feature,
                    "candidates": [dict(row) for row in rows],
                }, ensure_ascii=False, indent=2))
                return 0
            distribution = connection.execute(
                """SELECT candidate_count, COUNT(DISTINCT subject_id) AS alignment_features
                    FROM msdial_annotation_candidate WHERE run_id = ?
                    GROUP BY candidate_count ORDER BY candidate_count""",
                (args.run_id,),
            ).fetchall()
            if not distribution:
                return 1
            # An annotation with alternatives the search could not separate is not the same claim as one
            # without them, so the split is reported rather than left for a reader to derive.
            annotated = sum(row["alignment_features"] for row in distribution)
            ambiguous = sum(row["alignment_features"] for row in distribution if row["candidate_count"] > 1)
            print(json.dumps({
                "run_id": args.run_id,
                "annotated_alignment_features": annotated,
                "ambiguous_alignment_features": ambiguous,
                "candidate_rows": connection.execute(
                    "SELECT COUNT(*) FROM msdial_annotation_candidate WHERE run_id = ?",
                    (args.run_id,),
                ).fetchone()[0],
                "by_candidate_count": [dict(row) for row in distribution],
            }, ensure_ascii=False, indent=2))
            return 0
    if args.command == "show-annotations":
        with connect(args.database) as connection:
            rows = connection.execute(
                """SELECT subject_kind, annotation_kind,
                    COUNT(*) AS records,
                    SUM(CASE WHEN candidate_is_named = 0 THEN 1 ELSE 0 END) AS unnamed_reference,
                    SUM(CASE WHEN weighted_dot_product IS NOT NULL THEN 1 ELSE 0 END) AS with_dot_product
                    FROM msdial_annotation_result WHERE run_id = ?
                    GROUP BY subject_kind, annotation_kind
                    ORDER BY subject_kind, records DESC""",
                (args.run_id,),
            ).fetchall()
            if not rows:
                return 1
            # Only a named MS/MS match can support spectral-library evidence. A precursor-only row had no
            # product-ion spectrum at all, and an unnamed in-house record identifies no compound.
            eligible = connection.execute(
                """SELECT COUNT(*) FROM msdial_annotation_result
                    WHERE run_id = ? AND annotation_kind = 'msms_matched' AND candidate_is_named = 1""",
                (args.run_id,),
            ).fetchone()[0]
            print(json.dumps({
                "run_id": args.run_id,
                "by_kind": [dict(row) for row in rows],
                "spectral_library_eligible": eligible,
                "total": sum(row["records"] for row in rows),
            }, ensure_ascii=False, indent=2))
            return 0
    with connect(args.database) as connection:
        row = connection.execute(
            """SELECT r.run_id, r.output_directory,
                (SELECT COUNT(*) FROM feature f WHERE f.run_id = r.run_id) AS features,
                (SELECT COUNT(*) FROM spectrum s WHERE s.run_id = r.run_id) AS spectra,
                (SELECT COUNT(*) FROM alignment_feature a WHERE a.run_id = r.run_id) AS alignments
                FROM analysis_run r WHERE r.run_id = ?""",
            (args.run_id,),
        ).fetchone()
        if row is None:
            return 1
        print(json.dumps(dict(row), ensure_ascii=False, indent=2))
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
