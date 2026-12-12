"""Command-line entry points for building, searching, and evaluating."""

from __future__ import annotations

import argparse
import csv
import json
import sys
import tempfile
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path

from . import EXPERIMENT_VERSION, __version__
from .benchmark import run_benchmark
from .config import Configuration
from .evaluate import evaluate, stratify, summarize
from .index import cached_index, profile_index
from .io import atomic_output, read_fasta, read_jsonl, read_reference, write_json, write_jsonl
from .search import Searcher
from .simulate import generate_benchmark

_DEFAULT_CONFIG = Path("configs/pilot.json")
_RESULTS_ROOT = Path("results") / "runs" / EXPERIMENT_VERSION


def _configured(subparsers, command: str, help_text: str):
    parser = subparsers.add_parser(command, help=help_text)
    parser.add_argument("--config", type=Path, default=_DEFAULT_CONFIG)
    return parser


def _arguments(argv=None):
    parser = argparse.ArgumentParser(prog="probalign", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    build = _configured(commands, "index", "build a reusable reference word index")
    build.add_argument("--mode", choices=("weighted", "conventional"), default="weighted")
    build.add_argument("--profile", action="store_true", help="estimate weighted index counts without saving")
    search = _configured(commands, "search", "align FASTA queries against the reference")
    search.add_argument("--queries", type=Path, required=True)
    search.add_argument("--output", type=Path, help=f"JSONL path (default: a new directory under {_RESULTS_ROOT})")
    search.add_argument("--tsv", type=Path)
    search.add_argument("--seed-mode", choices=("weighted", "conventional"), default="weighted")
    search.add_argument("--scoring", choices=("probabilistic", "map"), default="probabilistic")
    search.add_argument("--word-length", type=int)
    search.add_argument("--rho", type=float)
    search.add_argument("--report-cutoff", type=float)
    search.add_argument("--aligned-strings", action="store_true")
    search.add_argument("--forward", action="store_true", help=argparse.SUPPRESS)
    search.add_argument("--rank", choices=("forward", "viterbi"), default="forward")
    simulate = _configured(commands, "simulate", "write reproducible FASTA queries and ground truth")
    simulate.add_argument("--output", type=Path, help=f"output directory (default: a new directory under {_RESULTS_ROOT})")
    metrics = commands.add_parser("evaluate", help="score a JSONL search result against known truth")
    metrics.add_argument("--truth", type=Path, required=True)
    metrics.add_argument("--hits", type=Path, required=True)
    metrics.add_argument("--output", type=Path)
    benchmark = _configured(commands, "benchmark", "run the V2 development pilot, calibration, and held-out tests")
    benchmark.add_argument("--output", type=Path, help=f"output directory (default: a new directory under {_RESULTS_ROOT})")
    benchmark.add_argument("--blast-bin", type=Path, help="directory containing blastn and makeblastdb")
    benchmark.add_argument("--skip-blast", action="store_true")
    benchmark.add_argument("--workers", type=int, default=1)
    benchmark.add_argument("--quick", action="store_true", help="smaller smoke benchmark covering the configured spans")
    return parser.parse_args(argv)


def _show(value):
    print(json.dumps(value, allow_nan=False, indent=2))


def _new_run_directory(command: str) -> Path:
    _RESULTS_ROOT.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return Path(tempfile.mkdtemp(prefix=f"{command}-{timestamp}-", dir=_RESULTS_ROOT))


def _from_config(config, reference, mode):
    return cached_index(
        config.cache_path, reference, config.lengths, mode, config.build_cutoffs,
        **config.index_limits,
    )


def _write_tsv(path, records):
    columns = (
        "query_id", "query_length", "status", "stop_reason", "rank", "strand",
        "query_start", "query_end", "reference_start", "reference_end",
        "viterbi_log_odds_bits", "forward_segment_log_odds_bits", "query_coverage", "cigar",
    )
    with atomic_output(path) as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for record in records:
            query_fields = {field: record[field] for field in columns[:4]}
            if record["hits"]:
                for rank, hit in enumerate(record["hits"], 1):
                    writer.writerow({**query_fields, **hit, "rank": rank})
            else:
                writer.writerow(query_fields)


def _run(args):
    if args.command == "evaluate":
        rows = evaluate(read_jsonl(args.truth), read_jsonl(args.hits))
        summary = {**summarize(rows), "strata": stratify(rows)}
        if args.output:
            write_json(args.output, summary)
        else:
            _show(summary)
        return

    config = Configuration.load(args.config)
    if args.command == "benchmark":
        command = "benchmark-quick" if args.quick else "benchmark"
        output = args.output if args.output is not None else _new_run_directory(command)
        summary = run_benchmark(config, output, quick=args.quick, blast_bin=args.blast_bin,
                                skip_blast=args.skip_blast, workers=args.workers)
        _show({
            "summary": str(output / "summary.json"), "blast": summary["blast"]["status"],
            "test_top1": {method: results["top1_recovery"] for method, results in summary["test"].items()},
        })
        return

    reference = read_reference(config.reference_path, config.confidence_path)
    if args.command == "index":
        if args.profile:
            if args.mode != "weighted":
                raise ValueError("index profiling estimates the weighted build")
            _show(profile_index(reference, config.lengths, config.build_cutoffs))
        else:
            index, path = _from_config(config, reference, args.mode)
            _show({"path": str(path), **index.metadata})
    elif args.command == "simulate":
        output = args.output if args.output is not None else _new_run_directory("simulate")
        info = generate_benchmark(reference, config.model, config.simulation, output,
                                  diagnostic_min_length=config.search.word_length)
        if args.output is None:
            _show({"output": str(output), "query_counts": info["query_counts"]})
        else:
            _show(info["query_counts"])
    elif args.command == "search":
        changes = {}
        for cli_name, name in (
            ("word_length", "word_length"), ("rho", "seed_rho"), ("report_cutoff", "report_cutoff"),
        ):
            value = getattr(args, cli_name)
            if value is not None:
                changes[name] = value
        params = replace(config.search, **changes)
        queries = list(read_fasta(args.queries))
        index, _ = _from_config(config, reference, args.seed_mode)
        engine = Searcher(reference, index, params, config.model, args.scoring)
        output = args.output if args.output is not None else _new_run_directory("search") / "hits.jsonl"
        if args.tsv is not None and args.tsv.resolve() == output.resolve():
            raise ValueError("JSONL and TSV outputs must have distinct paths")
        write_jsonl(output, (
            engine.align(identifier, sequence, include_strings=args.aligned_strings,
                         include_forward=args.rank == "forward" or args.forward) for identifier, sequence in queries
        ))
        if args.tsv is not None:
            _write_tsv(args.tsv, read_jsonl(output))
        if args.output is None:
            _show({"output": str(output)})


def main(argv=None):
    try:
        _run(_arguments(argv))
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as error:
        print(f"probalign: {error}", file=sys.stderr)
        return 1
    return 0
