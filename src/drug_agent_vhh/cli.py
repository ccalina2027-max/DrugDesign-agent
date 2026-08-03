from __future__ import annotations

import argparse
import json
import platform
import sys
from pathlib import Path

from . import __version__
from .config import load_config
from .io import read_fasta, sha256_file
from .models import TaskContext
from .prepare_fasta import convert_table_to_fasta
from .registry import build_tools, doctor_models, model_catalog
from .reporting import write_reports
from .selection import select_candidates, write_selection_report
from .tracking import RunStore
from .workflow import DeterministicWorkflow


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="drugdesign-agent-vhh",
        description="Traceable VHH evaluation workflow for PVRIG blockade.",
    )
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    doctor_parser = subparsers.add_parser(
        "doctor",
        help="Show model availability without changing model files.",
    )
    doctor_parser.add_argument(
        "--config",
        default="config/default.json",
        help="JSON configuration path.",
    )

    prepare = subparsers.add_parser(
        "prepare-fasta",
        help="Convert an XLSX or CSV candidate table to traceable FASTA.",
    )
    prepare.add_argument(
        "--input",
        required=True,
        help="Input .xlsx or .csv table path.",
    )
    prepare.add_argument(
        "--output",
        required=True,
        help="Output FASTA path.",
    )
    prepare.add_argument(
        "--id-column",
        required=True,
        help="Exact header of the candidate ID column.",
    )
    prepare.add_argument(
        "--sequence-column",
        required=True,
        help="Exact header of the amino-acid sequence column.",
    )
    prepare.add_argument(
        "--sheet",
        help="Exact XLSX worksheet name; defaults to the first worksheet.",
    )
    prepare.add_argument(
        "--header-row",
        type=int,
        default=1,
        help="One-based header row number (default: 1).",
    )
    prepare.add_argument(
        "--csv-encoding",
        default="utf-8-sig",
        help="CSV text encoding (default: utf-8-sig).",
    )
    prepare.add_argument(
        "--delimiter",
        help="Optional one-character CSV delimiter; otherwise auto-detected.",
    )
    prepare.add_argument(
        "--skip-invalid",
        action="store_true",
        help="Explicitly skip invalid rows and record them in the manifest.",
    )
    prepare.add_argument(
        "--force",
        action="store_true",
        help="Replace existing FASTA and manifest outputs.",
    )

    evaluate = subparsers.add_parser(
        "evaluate",
        help="Evaluate a multi-record VHH FASTA file.",
    )
    evaluate.add_argument("--input", required=True, help="Input FASTA path.")
    evaluate.add_argument(
        "--config",
        default="config/default.json",
        help="JSON configuration path.",
    )
    evaluate.add_argument(
        "--output",
        default="runs",
        help="Root directory for traceable run outputs.",
    )
    return parser


def doctor(args: argparse.Namespace) -> int:
    config = load_config(Path(args.config).resolve())
    models = doctor_models(config)
    payload = {
        "package_version": __version__,
        "python_version": platform.python_version(),
        "executable": sys.executable,
        "working_directory": str(Path.cwd()),
        "replaceable_and_tunable": True,
        "ready_model_count": sum(bool(item["ready"]) for item in models),
        "models": models,
        "catalog": model_catalog(config),
    }
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return 0 if all(item["ready"] for item in models) else 2


def prepare_fasta_command(args: argparse.Namespace) -> int:
    result = convert_table_to_fasta(
        input_path=args.input,
        output_path=args.output,
        id_column=args.id_column,
        sequence_column=args.sequence_column,
        sheet=args.sheet,
        header_row=args.header_row,
        csv_encoding=args.csv_encoding,
        delimiter=args.delimiter,
        skip_invalid=args.skip_invalid,
        force=args.force,
    )
    print(
        json.dumps(
            {
                "source": result["source"],
                "output": result["output"],
                "manifest_path": result["manifest_path"],
                "counts": result["counts"],
                "skipped_rows": result["skipped_rows"],
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def evaluate(args: argparse.Namespace) -> int:
    input_path = Path(args.input).resolve()
    config_path = Path(args.config).resolve() if args.config else None
    config = load_config(config_path)
    candidates = read_fasta(input_path)
    config_manifest = (
        {"source": "built_in_defaults"}
        if config_path is None
        else {"path": str(config_path), "sha256": sha256_file(config_path)}
    )
    project = config["project"]
    context = TaskContext(
        target=project["target"],
        ligand=project["ligand"],
        intended_mechanism=project["intended_mechanism"],
        molecular_format=project["molecular_format"],
        config=config,
    )
    workflow_config = config.get("workflow", {})
    workflow = DeterministicWorkflow(
        tools=build_tools(config),
        context=context,
        pipeline_version=workflow_config.get("pipeline_version", __version__),
        fail_fast=bool(workflow_config.get("fail_fast", False)),
    )
    run = workflow.run(
        candidates,
        input_manifest={
            "path": str(input_path),
            "sha256": sha256_file(input_path),
            "config": config_manifest,
        },
    )
    run_dir = RunStore(args.output).save(run)
    write_reports(run, run_dir)
    selection = select_candidates(run, config)
    write_selection_report(selection, run_dir)
    print(
        json.dumps(
            {
                "run_id": run.run_id,
                "candidate_count": len(run.assessments),
                "run_directory": str(run_dir.resolve()),
                "selected_candidate_count": len(selection["selected"]),
                "weighted_total_score_used": False,
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "doctor":
        raise SystemExit(doctor(args))
    if args.command == "prepare-fasta":
        try:
            raise SystemExit(prepare_fasta_command(args))
        except (OSError, ValueError) as exc:
            parser.exit(2, f"prepare-fasta error: {exc}\n")
    if args.command == "evaluate":
        raise SystemExit(evaluate(args))
    parser.error(f"Unknown command: {args.command}")
