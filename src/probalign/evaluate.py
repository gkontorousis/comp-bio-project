"""Evaluate locus recovery and recorded query-to-reference pairs."""

from __future__ import annotations

import math
from collections import Counter, defaultdict

import numpy as np

from .hits import aligned_pairs


class SeedObserver:
    """Audit seed and anchor recovery without influencing the search."""

    def __init__(self, truth: dict, word_length: int):
        self.strand = truth.get("strand")
        mapping = truth.get("query_to_reference", [])
        self.mapping = mapping if self.strand != "-" else mapping[::-1]
        self.word_length = word_length
        self.seed_on_truth = False
        self.anchor_on_truth = False

    def __call__(self, event, strand, query_position, reference_position):
        if strand != self.strand:
            return
        if event == "seed":
            if not self.seed_on_truth:
                self.seed_on_truth = all(
                    self.mapping[query_position + offset] == reference_position + offset
                    for offset in range(self.word_length)
                )
        elif self.mapping[query_position] == reference_position:
            self.anchor_on_truth = True


def _correct_pairs(hit, strand, true_pairs):
    pairs = set(aligned_pairs(hit))
    correct = len(pairs & true_pairs) if hit["strand"] == strand else 0
    return correct, len(pairs)


def recovers_locus(truth: dict, hit: dict) -> bool:
    if hit["strand"] != truth["strand"]:
        return False
    start, end = truth["source_start"], truth["source_end"]
    overlap = max(0, min(end, hit["reference_end"]) - max(start, hit["reference_start"]))
    return 4 * overlap >= 3 * (end - start)


def per_query(truth: dict, result: dict) -> dict:
    complete = result["status"] == "complete"
    hits = result["hits"] if complete else []
    positive = truth["kind"] == "positive"
    row = {
        "query_id": truth["query_id"], "kind": truth["kind"], "complete": complete,
        "reported": bool(hits), "reported_hits": len(hits), "source_block": truth.get("source_block"),
        "stop_reason": result.get("stop_reason"), "forward_ms": result.get("forward_ms"),
        "peak_rss_bytes": result.get("peak_rss_bytes"),
        "source_span": truth.get("source_span"), "confidence_group": truth.get("confidence_group"),
        "noise": truth.get("noise"), "search_ms": result.get("search_ms"),
        **result.get("counts", {}),
    }
    if not positive:
        return row
    true_pairs = {(q, r) for q, r in enumerate(truth["query_to_reference"]) if r is not None}
    recovered = [recovers_locus(truth, hit) for hit in hits[:5]]
    correct, proposed = _correct_pairs(hits[0], truth["strand"], true_pairs) if hits else (0, 0)
    return {
        **row, "top1": bool(recovered and recovered[0]), "top5": any(recovered),
        "pair_precision": correct / proposed if proposed else None,
        "pair_recall": correct / len(true_pairs) if hits and true_pairs else None,
        "query_coverage": hits[0]["query_coverage"] if hits else 0.0,
        "seed_on_truth": result.get("seed_on_truth"), "anchor_on_truth": result.get("anchor_on_truth"),
    }


def evaluate(truth_records, results) -> list[dict]:
    by_id = {}
    for result in results:
        key = result["query_id"]
        if key in by_id:
            raise ValueError(f"duplicate result for {key!r}")
        by_id[key] = result
    rows = []
    for truth in truth_records:
        key = truth["query_id"]
        if key not in by_id:
            raise ValueError(f"missing result for {key!r}")
        result = by_id.pop(key)
        if result["query_length"] != truth["query_length"]:
            raise ValueError(f"query length differs between truth and results for {key!r}")
        rows.append(per_query(truth, result))
    if by_id:
        raise ValueError(f"result for unknown query {next(iter(by_id))!r}")
    return rows


def reporting_cutoff(
    truth_records, results, *, score_key: str = "viterbi_log_odds_bits", rate: float = 0.01,
) -> float | None:
    # Compare per-query maxima, since a negative query with many hits counts once.
    controls = {row["query_id"] for row in truth_records if row["kind"] == "negative"}
    negatives = [r for r in results if r["query_id"] in controls and r["status"] == "complete"]
    if not negatives:
        raise ValueError("reporting cutoff calibration needs completed unrelated controls")
    allowed = math.floor(rate * len(negatives))
    scores = sorted(
        (max(hit[score_key] for hit in r["hits"]) for r in negatives if r["hits"]), reverse=True,
    )
    return math.nextafter(scores[allowed], math.inf) if len(scores) > allowed else None


def apply_reporting_cutoff(results, cutoff: float | None, *, score_key: str = "viterbi_log_odds_bits"):
    return [
        {**result, "reporting_cutoff_applied": cutoff,
         "hits": [hit for hit in result["hits"] if cutoff is None or hit[score_key] >= cutoff]}
        for result in results
    ]


def _mean(rows, key):
    values = [row[key] for row in rows if row.get(key) is not None]
    return float(np.mean(values)) if values else None


def summarize(rows) -> dict:
    positive = [row for row in rows if row["kind"] == "positive"]
    negative = [row for row in rows if row["kind"] == "negative"]
    completed_negatives = [row for row in negative if row["complete"]]
    timings = [row["search_ms"] for row in rows if row["search_ms"] is not None]
    result = {
        "queries": len(rows), "completed": sum(row["complete"] for row in rows),
        "positive_queries": len(positive), "negative_queries": len(negative),
        "completed_negatives": len(completed_negatives),
        "false_hits": sum(row["reported"] for row in completed_negatives),
        "false_hit_rate": _mean(completed_negatives, "reported"),
        "total_reported_control_hits": sum(row["reported_hits"] for row in completed_negatives),
        "mean_distinct_reported_control_hits": _mean(completed_negatives, "reported_hits"),
        "completed_positives": sum(row["complete"] for row in positive),
        "stop_reasons": dict(sorted(Counter(row["stop_reason"] for row in rows
                                           if row["stop_reason"]).items())),
        "top1_recoveries": sum(row["top1"] for row in positive),
        "top5_recoveries": sum(row["top5"] for row in positive),
        "top1_recovery": _mean(positive, "top1"), "top5_recovery": _mean(positive, "top5"),
        "aligned_pair_accuracy_queries": sum(row["pair_recall"] is not None for row in positive),
        "mean_pair_precision": _mean(positive, "pair_precision"),
        "mean_pair_recall": _mean(positive, "pair_recall"),
        "mean_query_coverage": _mean(positive, "query_coverage"),
        "seed_recall": _mean(positive, "seed_on_truth"),
        "anchor_recall": _mean(positive, "anchor_on_truth"),
        "median_query_ms": float(np.median(timings)) if timings else None,
        "p95_query_ms": float(np.percentile(timings, 95)) if timings else None,
    }
    for field in ("seed_hits", "ungapped_extensions", "ungapped_pairs", "passing_anchors",
                  "gapped_extensions", "gapped_dp_cells", "distinct_candidates", "forward_cells", "forward_ms"):
        result[f"mean_{field}"] = _mean(rows, field)
    return result


def stratify(rows) -> dict:
    strata = {}
    for fields in (("source_span",), ("noise",), ("confidence_group",),
                   ("source_span", "noise", "confidence_group")):
        groups = defaultdict(list)
        for row in rows:
            values = [row.get(field) for field in fields]
            if all(value is not None for value in values):
                groups["/".join(map(str, values))].append(row)
        strata["/".join(fields)] = {group: summarize(items) for group, items in sorted(groups.items())}
    return strata


def paired_recovery(left, right, *, metric: str = "top1", seed: int = 561) -> dict:
    """Bootstrap paired recovery differences by resampling source blocks."""
    right = {row["query_id"]: row for row in right if row["kind"] == "positive"}
    blocks = defaultdict(list)
    for row in left:
        if row["kind"] == "positive":
            other = right.pop(row["query_id"])
            blocks[row["source_block"]].append(int(row[metric]) - int(other[metric]))
    if right or not blocks:
        raise ValueError("paired recovery requires the same positive query set in both runs")
    differences = np.array([sum(values) for values in blocks.values()])
    counts = np.array([len(values) for values in blocks.values()])
    rng = np.random.default_rng(seed)
    resampled = rng.integers(len(blocks), size=(1000, len(blocks)))
    estimates = differences[resampled].sum(axis=1) / counts[resampled].sum(axis=1)
    return {
        "difference": float(differences.sum() / counts.sum()),
        "interval_95": np.quantile(estimates, [0.025, 0.975]).tolist() if len(blocks) > 1 else None,
        "blocks": len(blocks), "positive_queries": int(counts.sum()),
    }
