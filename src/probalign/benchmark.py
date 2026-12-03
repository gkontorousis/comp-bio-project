"""Run the prespecified development sweep and held-out comparisons."""

from __future__ import annotations

import platform
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from .blast import SCORE_KEY, blast_executables, make_map_database, search_map_database
from .config import Configuration
from .dp import anchored_viterbi, exact_viterbi
from .evaluate import (
    SeedObserver, apply_reporting_cutoff, evaluate, paired_recovery, reporting_cutoff,
    stratify, summarize,
)
from .hits import render_hit
from .index import cached_index, peak_rss_bytes, profile_index
from .io import base_codes, read_fasta, read_jsonl, read_reference, reverse_complement, write_json, write_jsonl
from .model import scoring_model
from .search import Searcher
from .simulate import generate_benchmark


def _search_set(reference, index, params, model_params, queries, truth):
    searcher = Searcher(reference, index, params, model_params)
    truth_by_id = {row["query_id"]: row for row in truth}
    results = []
    batch_started = time.perf_counter()
    for identifier, query in queries:
        row = truth_by_id[identifier]
        observer = SeedObserver(row, params.word_length) if row["kind"] == "positive" else None
        started = time.perf_counter()
        result = searcher.align(identifier, query, observe=observer)
        result["search_ms"] = (time.perf_counter() - started) * 1000
        if observer is not None:
            result.update(seed_on_truth=observer.seed_on_truth, anchor_on_truth=observer.anchor_on_truth)
        results.append(result)
    return results, time.perf_counter() - batch_started


def _tune(reference, index, config, queries, truth, quick):
    starting = replace(config.search, report_cutoff=0.0)
    settings = (
        ("seed_rho", (0.75, 0.80, 0.85)), ("x_u", (4.0, 8.0, 12.0)),
        ("t_u", (8.0, 12.0, 16.0)), ("x_g", (10.0, 12.0, 16.0)),
    )
    history = []
    visited = {}

    def run(params):
        if params in visited:
            return visited[params]
        print(f"Development: rho={params.seed_rho:g}, X_u={params.x_u}, "
              f"T_u={params.t_u}, X_g={params.x_g}", file=sys.stderr, flush=True)
        raw, seconds = _search_set(reference, index, params, config.model, queries, truth)
        cutoff = reporting_cutoff(truth, raw)
        filtered = apply_reporting_cutoff(raw, cutoff)
        rows = evaluate(truth, filtered)
        summary = summarize(rows)
        summary.update(report_cutoff=cutoff, search_seconds=seconds,
                       total_gapped_dp_cells=sum(row["gapped_dp_cells"] for row in rows))
        history.append({"settings": asdict(params), "metrics": summary})
        print(f"  top-1 {summary['top1_recoveries']}/{summary['positive_queries']}, "
              f"cells={summary['total_gapped_dp_cells']:,}, {seconds:.1f}s",
              file=sys.stderr, flush=True)
        visited[params] = (filtered, summary)
        return visited[params]

    params = starting
    results, overview = run(params)
    for name, values in () if quick else settings:
        incumbent = params
        for value in values:
            candidate = replace(incumbent, **{name: value})
            trial, metrics = run(candidate)
            new_rank = metrics["top1_recoveries"], -metrics["total_gapped_dp_cells"]
            current_rank = overview["top1_recoveries"], -overview["total_gapped_dp_cells"]
            if new_rank > current_rank:
                params, results, overview = candidate, trial, metrics
    return params, results, overview, history


def _source_spans(reference, params, queries, truth, mode: str):
    model = scoring_model(reference, params, mode)
    query_by_id = dict(queries)
    results = []
    for row in truth:
        identifier = row["query_id"]
        query = query_by_id[identifier]
        if row["strand"] == "-":
            query = reverse_complement(query)
        start, end = row["source_start"], row["source_end"]
        alignment = exact_viterbi(query, model.interval(start, end))
        hits = []
        if alignment is not None:
            shifted = replace(alignment, reference_start=alignment.reference_start + start,
                              reference_end=alignment.reference_end + start)
            hits.append(render_hit(shifted, query, reference.called, row["strand"]))
        results.append({"query_id": identifier, "query_length": len(query), "status": "complete",
                        "stop_reason": None, "hits": hits})
    return results


def _pruning_check(reference, model_params, search_params, queries, truth):
    model = scoring_model(reference, model_params)
    query_by_id = dict(queries)
    rows, seen = [], set()
    for row in truth:
        key = row["source_span"], row["noise"], row["confidence_group"]
        if key in seen:
            continue
        seen.add(key)
        query = query_by_id[row["query_id"]]
        mapping = row["query_to_reference"]
        if row["strand"] == "-":
            query, mapping = reverse_complement(query), mapping[::-1]
        start, end = row["source_start"], row["source_end"]
        pairs = [(q, r - start) for q, r in enumerate(mapping) if r is not None]
        q_anchor, r_anchor = pairs[len(pairs) // 2]
        interval = model.interval(start, end)
        exact = exact_viterbi(query, interval)
        encoded = base_codes(query)

        def run_anchored(drop):
            cells = 0

            def visit():
                nonlocal cells
                cells += 1

            aligned = anchored_viterbi(encoded, interval, q_anchor, r_anchor, drop, visit)
            return aligned, cells

        anchored, all_cells = run_anchored(float("inf"))
        drop = float("inf") if search_params.x_g is None else search_params.x_g
        pruned, pruned_cells = run_anchored(drop)
        rows.append({
            "query_id": row["query_id"], "anchor_source": "middle pair of recorded truth",
            "local_score": exact.score, "anchored_score": anchored.score,
            "pruned_score": pruned.score, "all_anchored_cells": all_cells,
            "pruned_cells": pruned_cells,
        })
    return rows


def run_benchmark(
    config: Configuration, output: Path, *, blast_bin: Path | None = None,
    quick: bool = False, skip_blast: bool = False,
) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    dataset = output / "queries"
    reference = read_reference(config.reference_path, config.confidence_path)
    settings = config.simulation
    if quick:
        settings = replace(settings, development_per_group=2, test_per_group=2,
                           controls_per_span=8, diagnostic_queries=4)
    manifest = generate_benchmark(reference, config.model, settings, dataset,
                                  diagnostic_min_length=config.search.word_length)
    sets = {
        split: (list(read_fasta(dataset / f"{split}.fa")),
                list(read_jsonl(dataset / f"{split}.truth.jsonl")))
        for split in ("development", "test", "hmm")
    }
    indexes, index_info = {}, {}
    print(f"Preparing {config.search.word_length}-mer seed indexes", file=sys.stderr, flush=True)
    profile = profile_index(reference, config.lengths, config.build_cutoffs)
    for mode in ("weighted", "conventional"):
        started = time.perf_counter()
        index, path = cached_index(config.cache_path, reference, config.lengths, mode,
                                   config.build_cutoffs, **config.index_limits)
        indexes[mode] = index
        index_info[mode] = {
            **index.metadata, "bytes": path.stat().st_size,
            "cache_access_or_build_seconds": time.perf_counter() - started,
        }

    dev_queries, dev_truth = sets["development"]
    test_queries, test_truth = sets["test"]
    params, weighted_dev, weighted_dev_summary, sweep = _tune(
        reference, indexes["weighted"], config, dev_queries, dev_truth, quick,
    )
    print("Running held-out searches and the conventional seed baseline", file=sys.stderr, flush=True)
    conventional_dev_raw, seconds = _search_set(
        reference, indexes["conventional"], params, config.model, dev_queries, dev_truth,
    )
    cutoffs = {
        "weighted": weighted_dev_summary["report_cutoff"],
        "conventional": reporting_cutoff(dev_truth, conventional_dev_raw),
    }
    conventional_dev = apply_reporting_cutoff(conventional_dev_raw, cutoffs["conventional"])
    conventional_dev_summary = {
        **summarize(evaluate(dev_truth, conventional_dev)), "search_seconds": seconds,
        "report_cutoff": cutoffs["conventional"],
    }
    development = {"weighted": weighted_dev_summary, "conventional": conventional_dev_summary}
    write_jsonl(output / "weighted.development.jsonl", weighted_dev)
    write_jsonl(output / "conventional.development.jsonl", conventional_dev)

    held_out, test_rows = {}, {}
    for method, index in indexes.items():
        raw, seconds = _search_set(reference, index, params, config.model, test_queries, test_truth)
        results = apply_reporting_cutoff(raw, cutoffs[method])
        rows = evaluate(test_truth, results)
        test_rows[method] = rows
        held_out[method] = {
            **summarize(rows), "search_seconds": seconds, "report_cutoff": cutoffs[method],
            "strata": stratify(rows),
        }
        write_jsonl(output / f"{method}.test.jsonl", results)
        write_jsonl(output / f"{method}.test.metrics.jsonl", rows)

    blast_settings = {"status": "skipped" if skip_blast else "unavailable"}
    executables = None if skip_blast else blast_executables(blast_bin)
    if executables is not None:
        print("Running local blastn on the MAP reference", file=sys.stderr, flush=True)
        blast_settings = make_map_database(reference, output / "blast", executables)
        blast_settings["status"] = "complete"
        blast_raw_dev, dev_seconds = search_map_database(
            reference, dataset / "development.fa", output / "blast" / "development.tsv",
            executables, blast_settings, max_hits=params.max_hits, overlap=params.overlap,
        )
        blast_cutoff = reporting_cutoff(dev_truth, blast_raw_dev, score_key=SCORE_KEY)
        blast_dev = apply_reporting_cutoff(blast_raw_dev, blast_cutoff, score_key=SCORE_KEY)
        blast_raw, seconds = search_map_database(
            reference, dataset / "test.fa", output / "blast" / "test.tsv", executables,
            blast_settings, max_hits=params.max_hits, overlap=params.overlap,
        )
        blast_test = apply_reporting_cutoff(blast_raw, blast_cutoff, score_key=SCORE_KEY)
        rows = evaluate(test_truth, blast_test)
        test_rows["map_blast"] = rows
        development["map_blast"] = {
            **summarize(evaluate(dev_truth, blast_dev)), "search_seconds": dev_seconds,
            "report_cutoff": blast_cutoff,
        }
        held_out["map_blast"] = {
            **summarize(rows), "search_seconds": seconds, "report_cutoff": blast_cutoff,
            "strata": stratify(rows),
        }
        write_jsonl(output / "map_blast.development.jsonl", blast_dev)
        write_jsonl(output / "map_blast.test.jsonl", blast_test)
        write_jsonl(output / "map_blast.test.metrics.jsonl", rows)

    hmm_report = None
    hmm_queries, hmm_truth = sets["hmm"]
    if hmm_truth:
        raw, _ = _search_set(reference, indexes["weighted"], params, config.model, hmm_queries, hmm_truth)
        hmm_results = apply_reporting_cutoff(raw, cutoffs["weighted"])
        hmm_report = summarize(evaluate(hmm_truth, hmm_results))
        write_jsonl(output / "weighted.hmm.jsonl", hmm_results)

    print("Comparing the two scorers on identical source spans", file=sys.stderr, flush=True)
    positives = [row for row in test_truth if row["kind"] == "positive"]
    source_span = {}
    for mode in ("map", "probabilistic"):
        source_results = _source_spans(reference, config.model, test_queries, positives, mode)
        rows = evaluate(positives, source_results)
        source_span[mode] = {**summarize(rows), "strata": stratify(rows)}
        write_jsonl(output / f"{mode}.source-span.metrics.jsonl", rows)

    check = _pruning_check(reference, config.model, params, test_queries, positives)
    write_jsonl(output / "anchored-pruning.metrics.jsonl", check)
    pruning = {
        "queries": len(check),
        "anchoring_changed_score": sum(row["local_score"] - row["anchored_score"] > 1e-9
                                       for row in check),
        "pruning_changed_score": sum(row["anchored_score"] - row["pruned_score"] > 1e-9
                                     for row in check),
        "exact_cells": sum(row["all_anchored_cells"] for row in check),
        "pruned_cells": sum(row["pruned_cells"] for row in check),
    }
    paired = {
        f"weighted_minus_{method}": paired_recovery(test_rows["weighted"], rows)
        for method, rows in test_rows.items() if method != "weighted"
    }
    summary = {
        "schema": 1, "quick": quick, "reference_length": len(reference.called),
        "environment": {
            "python": platform.python_version(), "numpy": np.__version__,
            "system": platform.system(), "machine": platform.machine(),
            "benchmark_process_peak_rss_bytes": peak_rss_bytes(),
        },
        "dataset": manifest, "index_profile": profile, "indexes": index_info,
        "starting_search": asdict(config.search), "selected_search": asdict(params),
        "model": asdict(config.model), "development_sweep": sweep,
        "development": development, "test": held_out, "paired_top1": paired,
        "source_span_scoring": source_span, "hmm_matched": hmm_report,
        "anchored_pruning": pruning, "blast": blast_settings,
    }
    write_json(output / "summary.json", summary)
    return summary
