"""Evaluate seed and ranking choices on the frozen final V2 panels."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import platform

from probalign._kernels import library
from probalign.benchmark import _METHODS, _RATES, _paired, _search_panel, _seed_availability
from probalign.config import Configuration
from probalign.evaluate import apply_reporting_cutoff, evaluate, recovers_locus, reporting_cutoff, stratify, summarize
from probalign.index import cached_index
from probalign.io import read_fasta, read_jsonl, read_reference, write_json, write_jsonl
from probalign.search import SearchParameters


def read_panel(fasta_path, truth_path):
    queries = dict(read_fasta(fasta_path))
    truth = list(read_jsonl(truth_path))
    return [(queries[row["query_id"]], row) for row in truth], truth


def compare_with_archive(current, archived):
    """Check that the repeated primary search yields identical scientific outputs."""
    fields = ("query_id", "status", "stop_reason", "hits")
    expected = list(read_jsonl(archived))
    if len(current) != len(expected):
        raise ValueError(f"different query counts from {archived}")
    for actual, previous in zip(current, expected, strict=True):
        if any(actual.get(key) != previous.get(key) for key in fields):
            raise ValueError(f"result differs from {archived} for {actual['query_id']}")


def rank_changes(truth, weighted_forward, weighted_viterbi):
    for row, forward, viterbi in zip(truth, weighted_forward, weighted_viterbi, strict=True):
        if row["kind"] != "positive" or forward["status"] != "complete":
            continue
        forward_correct, viterbi_correct = (
            bool(result["hits"] and recovers_locus(row, result["hits"][0]))
            for result in (forward, viterbi)
        )
        if forward_correct != viterbi_correct:
            yield {key: row[key] for key in ("query_id", "source_span", "confidence_group", "noise")} | {
                "moved": "into_first" if forward_correct else "out_of_first",
            }


def summarize_seed_availability(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["source_span"], row["confidence_group"]].append(row)
    return [
        {
            "source_span": span, "confidence_group": group, "sampled_loci": len(loci),
            "mean_fraction_without_word": sum(r["without_word"] / r["starts"] for r in loci) / len(loci),
            "mean_fraction_with_alternate": sum(r["with_alternate"] / r["starts"] for r in loci) / len(loci),
        }
        for (span, group), loci in sorted(grouped.items())
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("configs/pilot.json"))
    parser.add_argument("--panels", type=Path, default=Path("results/runs/v2/reproduction/tuning"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")

    config = Configuration.load(args.config)
    reference = read_reference(config.reference_path, config.confidence_path)
    archive = args.panels
    protocol_path = archive / "protocol.json"
    selection_path = archive / "frozen-selection.json"
    protocol = json.loads(protocol_path.read_text())
    selection = json.loads(selection_path.read_text())
    limits = {
        int(span): replace(SearchParameters(**params), **selection["selected"])
        for span, params in protocol["fixed_search_by_span"].items()
    }
    paths = {
        "development": (archive / "confirm-panel/queries.fa", archive / "confirm-panel/truth.jsonl"),
        "test": (archive / "held-out/test.fa", archive / "held-out/test.truth.jsonl"),
    }
    output = args.output
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "design.json", {
        "inputs_sha256": {
            str(path): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (args.config, config.reference_path, config.confidence_path,
                         protocol_path, selection_path, *paths["development"], *paths["test"])
        },
        "search_by_span": {span: asdict(params) for span, params in limits.items()},
        "model": asdict(config.model), "operating_points": _RATES,
        "environment": {"workers": args.workers, "compiled_kernels": library is not None,
                        "python": platform.python_version(), "machine": platform.machine()},
    })
    indexes = {}
    for mode in ("weighted", "conventional"):
        indexes[mode], _ = cached_index(config.cache_path, reference, config.lengths, mode,
                                        config.build_cutoffs, **config.index_limits)

    summaries, primary, elapsed = {}, {}, {}
    for split, panel_paths in paths.items():
        print(f"Searching the frozen {split} panel", flush=True)
        panel, truth = read_panel(*panel_paths)
        raw, elapsed[split] = _search_panel(reference, indexes, limits, config.model, panel, args.workers)
        weighted_archive = (archive / "confirm" / f"{selection['selected_name']}.before-cutoff.jsonl"
                            if split == "development" else archive / "evaluation/tuned.before-cutoff.jsonl")
        compare_with_archive(raw["weighted_forward"], weighted_archive)
        blast_archive = (archive / "blast/development.before-cutoff.jsonl" if split == "development"
                         else archive / "evaluation/map_blast.before-cutoff.jsonl")
        raw["map_blast"] = list(read_jsonl(blast_archive))
        if split == "development":
            cutoffs = {
                method: {point: reporting_cutoff(truth, rows, score_key=_METHODS[method], rate=rate)
                         for point, rate in _RATES.items()}
                for method, rows in raw.items()
            }
            if (cutoffs["weighted_forward"]["primary"] != selection["weighted_forward_cutoffs"][selection["selected_name"]]
                    or cutoffs["map_blast"]["primary"] != selection["blast_cutoff"]):
                raise ValueError("recalibration differs from the frozen primary cutoffs")
            write_json(output / "frozen-hit-cutoffs.json", cutoffs)

        summaries[split], primary[split] = {}, {}
        for method, rows in raw.items():
            if method != "map_blast":
                write_jsonl(output / f"{method}.{split}.before-cutoff.jsonl", rows)
            summaries[split][method] = {}
            for point, cutoff in cutoffs[method].items():
                filtered = apply_reporting_cutoff(rows, cutoff, score_key=_METHODS[method])
                metrics = evaluate(truth, filtered)
                summaries[split][method][point] = {
                    **summarize(metrics), "strata": stratify(metrics), "report_cutoff": cutoff,
                }
                if point == "primary":
                    primary[split][method] = metrics
                    if method != "map_blast":
                        write_jsonl(output / f"{method}.{split}.jsonl", filtered)
                        write_jsonl(output / f"{method}.{split}.metrics.jsonl", metrics)

    shifts = list(rank_changes(truth, raw["weighted_forward"], raw["weighted_viterbi"]))
    seed_rows = _seed_availability(reference, indexes["weighted"], config.search.word_length, truth)
    write_jsonl(output / "forward-precutoff-rank-changes.jsonl", shifts)
    write_jsonl(output / "sampled-locus-seed-availability.jsonl", seed_rows)
    write_json(output / "sampled-locus-seed-summary.json", summarize_seed_availability(seed_rows))
    held_out = primary["test"]
    write_json(output / "summary.json", {
        "operating_points": summaries,
        "paired": {method: _paired(held_out["weighted_forward"], held_out[method])
                   for method in ("called_forward", "weighted_viterbi", "map_blast")},
        "rank_changes": {direction: sum(row["moved"] == direction for row in shifts)
                         for direction in ("into_first", "out_of_first")},
        "concurrent_search_seconds": elapsed,
    })
    print(f"Saved the final-setting component comparisons in {output}", flush=True)


if __name__ == "__main__":
    main()
