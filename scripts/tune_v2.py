"""Run the extension-parameter tuning protocol in the V2 plan."""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from probalign.benchmark import _read_panel, _search_panel
from probalign.blast import SCORE_KEY, blast_executables, make_map_database, search_map_database
from probalign.config import Configuration
from probalign.evaluate import (
    apply_reporting_cutoff, evaluate, paired_recovery, reporting_cutoff, stratify, summarize,
)
from probalign.index import cached_index
from probalign.io import read_jsonl, read_reference, write_fasta, write_json, write_jsonl
from probalign.search import FORWARD_SCORE, SearchParameters
from probalign.simulate import generate_benchmark


@dataclass(frozen=True)
class Thresholds:
    x_u: int = 12
    t_u: int = 16
    x_g: int = 16

    @property
    def name(self):
        return f"xu{self.x_u}-tu{self.t_u}-xg{self.x_g}"


BASELINE = Thresholds()
CONFIRM_CONTROLS_PER_SPAN = 100
FRESH_CONTROLS_PER_SPAN = 200
FRESH_LOCI_PER_GROUP = 5
FRESH_SAMPLING_SEED = 2026121001


def development_subset(panel, *, loci_per_group, controls):
    counts = {}
    chosen = []
    for sequence, truth in panel:
        span = truth["source_span"]
        group = (span, truth.get("confidence_group"), truth.get("noise"))
        allowed = controls if truth["kind"] == "negative" else loci_per_group
        if counts.get(group, 0) < allowed:
            chosen.append((sequence, truth))
            counts[group] = counts.get(group, 0) + 1
    return chosen


def panel_files(root, panel):
    truth = [row for _, row in panel]
    write_fasta(root / "queries.fa", [(row["query_id"], seq) for seq, row in panel])
    write_jsonl(root / "truth.jsonl", truth)
    return truth


def outcome(truth, rows, cutoff, score_key):
    filtered = apply_reporting_cutoff(rows, cutoff, score_key=score_key)
    metrics = evaluate(truth, filtered)
    return {**summarize(metrics), "strata": stratify(metrics), "report_cutoff": cutoff}, filtered, metrics


def paired(left, right):
    result = {}
    spans = sorted({row["source_span"] for row in left if row["kind"] == "positive"})
    for span in [None, *spans]:
        left_panel = [r for r in left if span is None or r["source_span"] == span]
        right_panel = [r for r in right if span is None or r["source_span"] == span]
        result[str(span) if span is not None else "all"] = {
            metric: paired_recovery(left_panel, right_panel, metric=metric)
            for metric in ("top1", "top5")
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("configs/pilot.json"))
    parser.add_argument("--baseline", type=Path, default=Path("results/runs/v2/reproduction/baseline"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--blast-bin", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--compare-uncapped", action="store_true",
                        help="repeat the tuned held-out search with no gapped DP cap")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    baseline = args.baseline.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)

    start = time.perf_counter()
    cfg = Configuration.load(args.config)
    ref = read_reference(cfg.reference_path, cfg.confidence_path)
    executable = blast_executables(args.blast_bin)
    index, _ = cached_index(cfg.cache_path, ref, cfg.lengths, "weighted", cfg.build_cutoffs,
                            **cfg.index_limits)
    frozen = json.loads((baseline / "frozen-design.json").read_text())
    caps = {int(span): SearchParameters(**params) for span, params in frozen["search_by_span"].items()}
    original, _ = _read_panel(baseline / "queries", "development")
    screen_panel = development_subset(original, loci_per_group=2, controls=0)
    confirm_panel = development_subset(original, loci_per_group=3, controls=CONFIRM_CONTROLS_PER_SPAN)
    screen_truth = panel_files(out / "screen-panel", screen_panel)
    confirm_truth = panel_files(out / "confirm-panel", confirm_panel)
    protocol = {
        "baseline": str(baseline), "baseline_thresholds": asdict(BASELINE),
        "fixed_search_by_span": frozen["search_by_span"], "workers": args.workers,
        "screen_positives": len(screen_truth), "confirm_positives": sum(
            r["kind"] == "positive" for r in confirm_truth),
        "screen_selection": [
            "completed with a candidate covering at least 75% of source interval",
            "completion count", "fewer gapped DP cells", "baseline on exact ties",
        ],
        "confirmation_selection": [
            "top-1 locus recovery after calibration", "completion count",
            "fewer combined gapped and Forward DP cells", "baseline on exact ties",
        ],
        "false_hit_target": .01,
        "confirm_controls_per_span": CONFIRM_CONTROLS_PER_SPAN,
        "fresh_heldout_controls_per_span": FRESH_CONTROLS_PER_SPAN,
        "fresh_heldout_sampling_seed": FRESH_SAMPLING_SEED,
        "fresh_heldout_loci_per_span_and_confidence": dict.fromkeys(caps, FRESH_LOCI_PER_GROUP),
        "compare_uncapped_gapped_dp": args.compare_uncapped,
    }
    write_json(out / "protocol.json", protocol)

    def search(settings, panel, forward):
        limits = {span: replace(params, **asdict(settings)) for span, params in caps.items()}
        methods, elapsed = _search_panel(ref, {"weighted": index}, limits, cfg.model, panel,
                                         args.workers, forward=forward)
        return methods["weighted_forward" if forward else "weighted"], elapsed

    screened = {}

    def screen(settings):
        if settings in screened:
            return screened[settings]
        print(f"Screening {settings.name}", file=sys.stderr, flush=True)
        rows, elapsed = search(settings, screen_panel, False)
        metric_rows = evaluate(screen_truth, rows)
        for metric, raw in zip(metric_rows, rows):
            metric["best_proposed_locus_coverage"] = raw["best_proposed_locus_coverage"]
            metric["candidate_recovered"] = metric["best_proposed_locus_coverage"] >= .75
        stats = {
            "settings": asdict(settings), "queries": len(rows), "wall_seconds": elapsed,
            "completed": sum(r["complete"] for r in metric_rows),
            "complete_candidate_recoveries": sum(r["complete"] and r["candidate_recovered"] for r in metric_rows),
            "candidate_recoveries_including_incomplete": sum(r["candidate_recovered"] for r in metric_rows),
            "top1_viterbi_pre_cutoff": sum(r["top1"] for r in metric_rows),
            "gapped_dp_cells": sum(r["gapped_dp_cells"] for r in metric_rows),
            "ungapped_pairs": sum(r["ungapped_pairs"] for r in metric_rows),
            "by_span": stratify(metric_rows)["source_span"],
        }
        screened[settings] = stats
        write_jsonl(out / "screen" / f"{settings.name}.jsonl", metric_rows)
        write_json(out / "screen-summary.json", {k.name: v for k, v in screened.items()})
        print(f"  complete recoverable candidates {stats['complete_candidate_recoveries']}/{len(rows)}"
              f" ({stats['completed']} complete, {elapsed:.1f}s)", file=sys.stderr, flush=True)
        return stats

    def screen_rank(k):
        row = screened[k]
        return row["complete_candidate_recoveries"], row["completed"], -row["gapped_dp_cells"], k == BASELINE

    for drop in (16, 24, 32):
        screen(replace(BASELINE, x_g=drop))
    best_wider = max((k for k in screened if k.x_g > 16), key=screen_rank)
    for trigger in (12, 20, 24, 28, 32):
        screen(replace(best_wider, t_u=trigger))
    # Check larger drops with the best score gate even if they strained the
    # work caps at the original gate.
    best_trigger = max((k for k in screened if k.x_g == best_wider.x_g), key=screen_rank)
    for drop in (16, 24, 32):
        screen(replace(best_trigger, x_g=drop))
    best_gapped = max(screened, key=screen_rank)
    for ungapped in (8, 16):
        screen(replace(best_gapped, x_u=ungapped))

    finalists = [BASELINE, *sorted((k for k in screened if k != BASELINE),
                                   key=screen_rank, reverse=True)[:2]]
    confirmed = {}
    for settings in finalists:
        print(f"Confirming {settings.name} with Forward and the development controls",
              file=sys.stderr, flush=True)
        rows, elapsed = search(settings, confirm_panel, True)
        cutoff = reporting_cutoff(confirm_truth, rows, score_key=FORWARD_SCORE)
        stats, filtered, metrics = outcome(confirm_truth, rows, cutoff, FORWARD_SCORE)
        confirmed[settings] = {**stats, "settings": asdict(settings), "wall_seconds": elapsed,
                               "combined_dp_cells": sum(row["gapped_dp_cells"] + row["forward_cells"]
                                                        for row in metrics)}
        write_jsonl(out / "confirm" / f"{settings.name}.before-cutoff.jsonl", rows)
        write_jsonl(out / "confirm" / f"{settings.name}.jsonl", filtered)
        write_jsonl(out / "confirm" / f"{settings.name}.metrics.jsonl", metrics)
        write_json(out / "confirmation-summary.json", {k.name: v for k, v in confirmed.items()})

    def confirm_rank(k):
        row = confirmed[k]
        return row["top1_recoveries"], row["completed_positives"], -row["combined_dp_cells"], k == BASELINE

    selected = max(confirmed, key=confirm_rank)
    print(f"Selected {selected.name}", file=sys.stderr, flush=True)
    blast = make_map_database(ref, out / "blast", executable)
    blast_dev, blast_dev_time = search_map_database(
        ref, out / "confirm-panel" / "queries.fa", out / "blast" / "development.tsv",
        executable, blast,
    )
    blast_cutoff = reporting_cutoff(confirm_truth, blast_dev, score_key=SCORE_KEY)
    blast_dev_stats, _, _ = outcome(confirm_truth, blast_dev, blast_cutoff, SCORE_KEY)
    write_jsonl(out / "blast" / "development.before-cutoff.jsonl", blast_dev)
    write_json(out / "frozen-selection.json", {
        "selected": asdict(selected), "selected_name": selected.name,
        "finalists": [k.name for k in finalists],
        "weighted_forward_cutoffs": {k.name: v["report_cutoff"] for k, v in confirmed.items()},
        "blast_cutoff": blast_cutoff, "blast_development": blast_dev_stats,
    })

    prior_test = list(read_jsonl(baseline / "queries" / "test.truth.jsonl"))
    excluded = {span: {row["source_start"] for row in prior_test
                       if row["kind"] == "positive" and row["source_span"] == span} for span in caps}
    fresh_settings = replace(cfg.simulation, test_per_group=FRESH_LOCI_PER_GROUP,
                             controls_per_span=FRESH_CONTROLS_PER_SPAN, diagnostic_queries=0)
    generate_benchmark(ref, cfg.model, fresh_settings, out / "held-out",
                       split_names=("test",),
                       sampling_seed=FRESH_SAMPLING_SEED, excluded_test_starts=excluded)
    panel, truth = _read_panel(out / "held-out", "test")
    for row in truth:
        if row["kind"] == "positive":
            assert row["source_start"] not in excluded[row["source_span"]]

    evaluation, metrics_by_method = {}, {}

    def save_evaluation(method, rows, cutoff, score_key, elapsed):
        stats, filtered, metrics = outcome(truth, rows, cutoff, score_key)
        evaluation[method] = {**stats, "search_seconds": elapsed}
        metrics_by_method[method] = metrics
        write_jsonl(out / "evaluation" / f"{method}.before-cutoff.jsonl", rows)
        write_jsonl(out / "evaluation" / f"{method}.jsonl", filtered)
        write_jsonl(out / "evaluation" / f"{method}.metrics.jsonl", metrics)

    for method, settings in (("original", BASELINE), ("tuned", selected)):
        print(f"Evaluating {method} settings on fresh held-out queries", file=sys.stderr, flush=True)
        if method == "tuned" and settings == BASELINE:
            raw, elapsed = original_raw, original_elapsed
        else:
            raw, elapsed = search(settings, panel, True)
        if method == "original":
            original_raw, original_elapsed = raw, elapsed
        save_evaluation(method, raw, confirmed[settings]["report_cutoff"], FORWARD_SCORE, elapsed)

    if args.compare_uncapped:
        print("Evaluating tuned settings without the gapped DP cap", file=sys.stderr, flush=True)
        uncapped_limits = {span: replace(params, **asdict(selected), max_dp_cells=None)
                           for span, params in caps.items()}
        methods, elapsed = _search_panel(ref, {"weighted": index}, uncapped_limits,
                                         cfg.model, panel, args.workers)
        save_evaluation("tuned_uncapped", methods["weighted_forward"],
                        confirmed[selected]["report_cutoff"], FORWARD_SCORE, elapsed)

    print("Evaluating MAP-reference BLASTn on the same queries", file=sys.stderr, flush=True)
    blast_test, elapsed = search_map_database(
        ref, out / "held-out" / "test.fa", out / "blast" / "test.tsv", executable, blast,
    )
    save_evaluation("map_blast", blast_test, blast_cutoff, SCORE_KEY, elapsed)
    summary = {
        "protocol": protocol, "selected": asdict(selected), "selected_name": selected.name,
        "screen": {k.name: v for k, v in screened.items()},
        "confirmation": {k.name: v for k, v in confirmed.items()}, "evaluation": evaluation,
        "paired": {method: paired(metrics_by_method["tuned"], metrics_by_method[method])
                   for method in evaluation if method != "tuned"},
        "blast": {**blast, "development_search_seconds": blast_dev_time},
        "elapsed_seconds": time.perf_counter() - start,
    }
    write_json(out / "summary.json", summary)
    print(json.dumps({"output": str(out), "selected": summary["selected"],
                      "top1": {k: v["top1_recovery"] for k, v in evaluation.items()}}, indent=2))


if __name__ == "__main__":
    main()
