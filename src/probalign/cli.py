"""Command-line entry points for building, searching, and evaluating."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

from .benchmark import run_benchmark
from .config import Configuration
from .evaluate import evaluate, stratify, summarize
from .index import cached_index, profile_index
from .io import atomic_output, read_fasta, read_jsonl, read_reference, write_json, write_jsonl
from .search import Searcher
from .simulate import generate_benchmark

_DEFAULT_CONFIG = Path("configs/pilot.json")


def _configured(subparsers, command: str, help_text: str):
    parser = subparsers.add_parser(command, help=help_text)
    parser.add_argument("--config", type=Path, default=_DEFAULT_CONFIG)
    return parser


def _arguments(argv=None):
    parser = argparse.ArgumentParser(prog="probalign", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = _configured(commands, "index", "build a reusable reference word index")
    build.add_argument("--mode", choices=("weighted", "conventional"), default="weighted")
    build.add_argument("--profile", action="store_true", help="estimate weighted index counts without saving")
    search = _configured(commands, "search", "align FASTA queries against the reference")
    search.add_argument("--queries", type=Path, required=True)
    search.add_argument("--output", type=Path, required=True)
    search.add_argument("--tsv", type=Path)
    search.add_argument("--seed-mode", choices=("weighted", "conventional"), default="weighted")
    search.add_argument("--scoring", choices=("probabilistic", "map"), default="probabilistic")
    search.add_argument("--word-length", type=int)
    search.add_argument("--rho", type=float)
    search.add_argument("--report-cutoff", type=float)
    search.add_argument("--aligned-strings", action="store_true")
    search.add_argument("--forward", action="store_true", help="score the reported fixed intervals with Forward")
    simulate = _configured(commands, "simulate", "write reproducible FASTA queries and ground truth")
    simulate.add_argument("--output", type=Path, required=True)
    metrics = commands.add_parser("evaluate", help="score a JSONL search result against known truth")
    metrics.add_argument("--truth", type=Path, required=True)
    metrics.add_argument("--hits", type=Path, required=True)
    metrics.add_argument("--output", type=Path)
    benchmark = _configured(commands, "benchmark", "run the development sweep and held-out tests")
    benchmark.add_argument("--output", type=Path, required=True)
    benchmark.add_argument("--blast-bin", type=Path, help="directory containing blastn and makeblastdb")
    benchmark.add_argument("--skip-blast", action="store_true")
    benchmark.add_argument("--quick", action="store_true", help="small smoke benchmark without threshold sweeps")
    return parser.parse_args(argv)


def _show(value):
    print(json.dumps(value, allow_nan=False, indent=2))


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
        summary = run_benchmark(config, args.output, quick=args.quick, blast_bin=args.blast_bin,
                                skip_blast=args.skip_blast)
        _show({
            "summary": str(args.output / "summary.json"), "blast": summary["blast"]["status"],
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
        info = generate_benchmark(reference, config.model, config.simulation, args.output,
                                  diagnostic_min_length=config.search.word_length)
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
        if args.tsv is not None and args.tsv.resolve() == args.output.resolve():
            raise ValueError("JSONL and TSV outputs must have distinct paths")
        write_jsonl(args.output, (
            engine.align(identifier, sequence, include_strings=args.aligned_strings,
                         include_forward=args.forward) for identifier, sequence in queries
        ))
        if args.tsv is not None:
            _write_tsv(args.tsv, read_jsonl(args.output))


def main(argv=None):
    try:
        _run(_arguments(argv))
    except (OSError, ValueError, TypeError, KeyError, RuntimeError) as error:
        print(f"probalign: {error}", file=sys.stderr)
        return 1
    return 0
