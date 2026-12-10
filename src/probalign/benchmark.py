"""Run the V2 development pilot, calibration, and held-out comparisons."""

from __future__ import annotations

import math
import multiprocessing as mp
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from . import EXPERIMENT_VERSION, __version__
from ._kernels import library
from .blast import SCORE_KEY, blast_executables, make_map_database, search_map_database
from .config import Configuration
from .evaluate import (
    SeedObserver, apply_reporting_cutoff, evaluate, paired_recovery, recovers_locus,
    reporting_cutoff, stratify, summarize,
)
from .hits import rank_hits
from .index import cached_index, peak_rss_bytes, profile_index
from .io import read_fasta, read_jsonl, read_reference, write_json, write_jsonl
from .search import FORWARD_SCORE, VITERBI_SCORE, Searcher
from .simulate import generate_benchmark

_METHODS = {
    "weighted_forward": FORWARD_SCORE,
    "weighted_viterbi": VITERBI_SCORE,
    "called_forward": FORWARD_SCORE,
    "map_blast": SCORE_KEY,
}
_RATES = {"primary": .01, "lower_false_hit_target": .005, "higher_false_hit_target": .02}
_LIMIT_FIELDS = {
    "seed_hit_limit": "max_seed_hits", "ungapped_pair_limit": "max_ungapped_pairs",
    "dp_cell_limit": "max_dp_cells",
}
_PILOT_MAXIMA = {
    "max_seed_hits": 400_000, "max_ungapped_pairs": 160_000_000, "max_dp_cells": 16_000_000,
}
_SEARCHERS = {}


def _read_panel(directory, split):
    queries = dict(read_fasta(directory / f"{split}.fa"))
    truth = list(read_jsonl(directory / f"{split}.truth.jsonl"))
    return [(queries[row["query_id"]], row) for row in truth], truth


def _rank(result, scoring, params):
    result = {**result, "configuration": {**result["configuration"], "ranking_score": scoring}}
    result["hits"] = rank_hits(
        result["hits"], -math.inf, params.max_hits, params.overlap, score_key=scoring,
    )
    if scoring == VITERBI_SCORE:
        result["search_ms"] -= result["forward_ms"]
        result["forward_ms"] = 0.0
        result["counts"] = {**result["counts"], "forward_cells": 0}
        result["timing"] = "shared search time with Forward scoring time subtracted"
    return result


def _search_query(task):
    mode, params, sequence, truth, include_forward = task
    engine = _SEARCHERS[mode, params]
    observer = SeedObserver(truth, params.word_length) if truth["kind"] == "positive" else None
    started = time.perf_counter()
    result = engine.align(truth["query_id"], sequence, observe=observer, raw=True,
                          include_forward=include_forward)
    result["search_ms"] = (time.perf_counter() - started) * 1000
    result["peak_rss_bytes"] = peak_rss_bytes()
    if observer:
        result.update(seed_on_truth=observer.seed_on_truth, anchor_on_truth=observer.anchor_on_truth)
        result["best_proposed_locus_coverage"] = max((
            max(0, min(hit["reference_end"], truth["source_end"])
                - max(hit["reference_start"], truth["source_start"])) / truth["source_span"]
            for hit in result["hits"] if hit["strand"] == truth["strand"]
        ), default=0.0)
    if not include_forward:
        return _rank(result, VITERBI_SCORE, params),
    primary = _rank(result, FORWARD_SCORE, params)
    return (primary, _rank(result, VITERBI_SCORE, params)) if mode == "weighted" else (primary,)


def _search_panel(reference, indexes, limits, model, panel, workers, *, forward=True):
    # Workers inherit the decoded indexes and read-only score arrays on POSIX.
    # The single-worker path runs on any platform.
    prepare = set(limits.values())
    _SEARCHERS.update({(mode, params): Searcher(reference, index, params, model)
                       for mode, index in indexes.items() for params in prepare})
    if len(prepare) > 1:
        # Span-specific limits do not change emissions. Share their arrays.
        for mode in indexes:
            common = _SEARCHERS[mode, next(iter(prepare))]
            for params in prepare:
                _SEARCHERS[mode, params].model = common.model
    tasks = [(mode, limits[truth["source_span"]], query, truth, forward)
             for query, truth in panel for mode in indexes]
    methods = {}
    started = time.perf_counter()
    try:
        pool = ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("fork")) if workers > 1 else None
        iterator = pool.map(_search_query, tasks, chunksize=1) if pool else map(_search_query, tasks)
        try:
            for number, (task, outcome) in enumerate(zip(tasks, iterator), 1):
                mode = task[0]
                names = (("weighted_forward", "weighted_viterbi") if mode == "weighted" else
                         ("called_forward",)) if forward else (mode,)
                for name, result in zip(names, outcome):
                    methods.setdefault(name, []).append(result)
                if len(tasks) >= 100 and (number % 100 == 0 or number == len(tasks)):
                    print(f"  {number}/{len(tasks)} searches processed ({time.perf_counter()-started:.0f}s)",
                          file=sys.stderr, flush=True)
        finally:
            if pool:
                pool.shutdown()
    finally:
        _SEARCHERS.clear()
    return methods, time.perf_counter() - started


def _pilot(config, output, reference, indexes, workers):
    spans = tuple(span for span in config.simulation.spans if span >= 5_000)
    limits = dict.fromkeys(config.simulation.spans, config.search)
    if not spans:
        return limits, [], {}
    settings = replace(config.simulation, spans=spans, development_per_group=1,
                       controls_per_span=3, diagnostic_queries=0)
    generate_benchmark(reference, config.model, settings, output / "queries",
                       split_names=("development",))
    panel, truth = _read_panel(output / "queries", "development")
    history = []
    # Measure candidate generation cheaply while resolving caps, then time the
    # full primary search once using the selected limits.
    while True:
        trial, seconds = _search_panel(reference, indexes, limits, config.model, panel, workers,
                                       forward=False)
        next_limits = limits.copy()
        for results in trial.values():
            for result, row in zip(results, truth):
                span, reason = row["source_span"], result["stop_reason"]
                if reason in _LIMIT_FIELDS:
                    field = _LIMIT_FIELDS[reason]
                    value = getattr(limits[span], field)
                    updated = max(value, min(2 * value, _PILOT_MAXIMA[field]))
                    next_limits[span] = replace(next_limits[span], **{field: updated})
        history.append({"limits": {span: asdict(limits[span]) for span in spans},
                        "seconds": seconds,
                        "methods": {method: stratify(evaluate(truth, rows))["source_span"]
                                    for method, rows in trial.items()}})
        if next_limits == limits:
            break
        limits = next_limits
    write_json(output / "cap_trials.json", history)
    measured, seconds = _search_panel(reference, indexes, limits, config.model, panel, workers)
    for method, rows in measured.items():
        write_jsonl(output / f"{method}.jsonl", rows)
    overview = {name: stratify(evaluate(truth, rows)) for name, rows in measured.items()}
    write_json(output / "summary.json", {"wall_seconds": seconds, "methods": overview})
    timings = {}
    for method in ("weighted_forward", "called_forward"):
        for result, row in zip(measured[method], truth):
            if row["kind"] == "positive":
                timings.setdefault(row["source_span"], []).append(result["search_ms"] / 1000)
    return limits, history, timings


def _seed_availability(reference, index, word_length, truths):
    n = len(reference.called) - word_length + 1
    counts = np.bincount(index.positions, minlength=n)[:n]
    # Every indexed word at a start other than the called spelling is an
    # alternate, including references where a called base need not be MAP.
    called = np.zeros(n, dtype=bool)
    for start in np.flatnonzero(counts):
        word = reference.called[start:start + word_length]
        where = index._offsets_by_word.get(word)
        if where is not None:
            positions = index.positions[where]
            offset = positions.searchsorted(start)
            called[start] = offset < len(positions) and positions[offset] == start
    missing = np.r_[0, np.cumsum(counts == 0)]
    alternate = np.r_[0, np.cumsum(counts > called)]
    rows = {}
    for row in truths:
        if row["kind"] != "positive" or row["source_span"] < word_length:
            continue
        start, end, span = row["source_start"], row["source_end"], row["source_span"]
        key = (start, end)
        stop = end - word_length + 1
        rows[key] = {"source_start": start, "source_end": end, "source_span": span,
                     "confidence_group": row["confidence_group"], "source_block": row["source_block"],
                     "starts": stop - start, "without_word": int(missing[stop] - missing[start]),
                     "with_alternate": int(alternate[stop] - alternate[start])}
    return list(rows.values())


def _paired(left, right):
    panels = {"all": lambda row: True}
    for row in left:
        if row["kind"] == "positive":
            span, group, noise = (row["source_span"], row["confidence_group"], row["noise"])
            panels[str(span)] = lambda candidate, s=span: candidate["source_span"] == s
            panels[f"{span}/{noise}/{group}"] = (
                lambda candidate, s=span, g=group, n=noise: (candidate["source_span"],
                    candidate["confidence_group"], candidate["noise"]) == (s, g, n)
            )
    return {key: {metric: paired_recovery(
                [r for r in left if select(r)], [r for r in right if select(r)], metric=metric,
            ) for metric in ("top1", "top5")} for key, select in panels.items()}


def run_benchmark(
    config: Configuration, output: Path, *, blast_bin: Path | None = None,
    quick: bool = False, skip_blast: bool = False, workers: int = 1,
) -> dict:
    if workers < 1:
        raise ValueError("workers must be positive")
    executables = None if skip_blast else blast_executables(blast_bin)
    if not skip_blast and executables is None:
        raise ValueError("BLAST+ is required for the benchmark. Set --blast-bin or explicitly use --skip-blast.")
    if (output / "summary.json").exists():
        raise ValueError("choose a new output directory to preserve the completed benchmark")
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    reference = read_reference(config.reference_path, config.confidence_path)
    settings = config.simulation
    if quick:
        settings = replace(settings, development_per_group=1, test_per_group=1, controls_per_span=4,
                           diagnostic_queries=0)
    indexes, index_info = {}, {}
    print(f"Preparing {config.search.word_length}-mer indexes", file=sys.stderr, flush=True)
    profile = profile_index(reference, config.lengths, config.build_cutoffs)
    for mode in ("weighted", "conventional"):
        begin = time.perf_counter()
        index, path = cached_index(config.cache_path, reference, config.lengths, mode,
                                   config.build_cutoffs, **config.index_limits)
        indexes[mode] = index
        index_info[mode] = {**index.metadata, "bytes": path.stat().st_size,
                            "cache_access_or_build_seconds": time.perf_counter() - begin}
    blast = {"status": "skipped"}
    if executables:
        blast = make_map_database(reference, output / "blast", executables)
        blast["status"] = "complete"

    print("Measuring long-span feasibility on development queries", file=sys.stderr, flush=True)
    limits, trials, seconds_by_span = _pilot(config, output / "feasibility", reference, indexes, workers)
    # Keep the long cohorts balanced. Use a development estimate of execution
    # work per span to limit the scale of the held-out positive panels.
    budget_seconds = 450
    projected = {span: float(np.mean(samples)) * 2 for span, samples in seconds_by_span.items()}
    counts = {span: min(settings.test_per_group, max(2, int(budget_seconds / (9 * seconds))))
              for span, seconds in projected.items() if seconds > 0}
    dataset = output / "queries"
    manifest = generate_benchmark(reference, config.model, settings, dataset,
                                  test_counts_by_span=counts)
    freeze = {"search_by_span": {span: asdict(params) for span, params in limits.items()},
              "test_positives_per_group": {span: counts.get(span, settings.test_per_group)
                                           for span in settings.spans},
              "positive_time_budget_seconds_per_long_span": budget_seconds,
              "pilot_estimated_seconds_per_positive": projected,
              "feasibility_trials": len(trials), "operating_point_targets": _RATES}
    write_json(output / "frozen-design.json", freeze)

    summaries, comparison, wall_times = {}, {}, {}
    for split in ("development", "test"):
        print(f"Running {split} panel", file=sys.stderr, flush=True)
        panel, truth = _read_panel(dataset, split)
        if split == "test":
            seed_rows = _seed_availability(reference, indexes["weighted"], config.search.word_length, truth)
            write_jsonl(output / "sampled-locus-seed-availability.jsonl", seed_rows)
        raw, seconds = _search_panel(reference, indexes, limits, config.model, panel, workers)
        wall_times[split] = {"probalign_concurrent_search_seconds": seconds}
        if executables:
            raw["map_blast"], wall_times[split]["blast_search_seconds"] = search_map_database(
                reference, dataset / f"{split}.fa", output / "blast" / f"{split}.tsv",
                executables, blast, max_hits=config.search.max_hits, overlap=config.search.overlap,
            )
        if split == "development":
            cutoffs = {
                name: {point: reporting_cutoff(truth, rows, score_key=_METHODS[name], rate=rate)
                       for point, rate in _RATES.items()} for name, rows in raw.items()
            }
            write_json(output / "frozen-hit-cutoffs.json", cutoffs)
        summaries[split], comparison[split] = {}, {}
        for name, rows in raw.items():
            write_jsonl(output / f"{name}.{split}.before-cutoff.jsonl", rows)
            for point, cutoff in cutoffs[name].items():
                filtered = apply_reporting_cutoff(rows, cutoff, score_key=_METHODS[name])
                metrics = evaluate(truth, filtered)
                summaries[split].setdefault(name, {})[point] = {
                    **summarize(metrics), "strata": stratify(metrics), "report_cutoff": cutoff,
                }
                if point == "primary":
                    comparison[split][name] = metrics
                    write_jsonl(output / f"{name}.{split}.jsonl", filtered)
                    write_jsonl(output / f"{name}.{split}.metrics.jsonl", metrics)
        if split == "test":
            shifts = []
            for row, forward, viterbi in zip(truth, raw["weighted_forward"], raw["weighted_viterbi"]):
                if row["kind"] != "positive" or forward["status"] != "complete":
                    continue
                correctness = [bool(result["hits"] and recovers_locus(row, result["hits"][0]))
                               for result in (forward, viterbi)]
                if correctness[0] != correctness[1]:
                    shifts.append({key: row[key] for key in ("query_id", "source_span", "noise",
                                   "confidence_group")} | {"moved": "into_first" if correctness[0]
                                                           else "out_of_first"})
            write_jsonl(output / "forward-precutoff-rank-changes.jsonl", shifts)
    held_out = comparison["test"]
    pairs = {f"weighted_forward_minus_{name}": _paired(held_out["weighted_forward"], rows)
             for name, rows in held_out.items() if name != "weighted_forward"}
    summary = {
        "schema": 2, "software_version": __version__, "experiment_version": EXPERIMENT_VERSION,
        "quick": quick, "reference_length": len(reference.called),
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "system": platform.system(), "machine": platform.machine(),
                        "search_workers": workers, "compiled_kernels": library is not None},
        "model": asdict(config.model), "dataset": manifest, "design": freeze,
        "index_profile": profile, "indexes": index_info, "blast": blast,
        "development": {name: points["primary"] for name, points in summaries["development"].items()},
        "test": {name: points["primary"] for name, points in summaries["test"].items()},
        "operating_points": summaries, "paired": pairs, "wall_times": wall_times,
        "rank_changes": {direction: sum(row["moved"] == direction for row in shifts)
                         for direction in ("into_first", "out_of_first")},
        "wall_seconds": time.perf_counter() - started,
    }
    write_json(output / "summary.json", summary)
    return summary
