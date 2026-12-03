"""Render the five-page research report from a saved benchmark summary."""

import argparse
import json
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
METHODS = (
    ("weighted", "Weighted seeds + pair-HMM"),
    ("conventional", "Called seeds + pair-HMM"),
    ("map_blast", r"MAP reference + \texttt{blastn}"),
)


def percentage(value):
    return "--" if value is None else f"{100 * value:.1f}" + r"\%"


def points(value):
    return f"{100 * value:+.1f}"


def count(value):
    return f"{value:,}"


def mib(value):
    return f"{value / 2**20:.1f}"


def table_rows(rows):
    return "\n".join(" & ".join(row) + r" \\" for row in rows)


def macros(summary):
    dataset, test = summary["dataset"], summary["test"]
    indexes = summary["indexes"]
    chosen = summary["selected_search"]
    noise_names = {"none": "No added edits", "moderate": "Moderate", "stress": "Stress"}
    method_rows, confidence_rows, noise_rows, work_rows = [], [], [], []
    for method, label in METHODS:
        if method not in test:
            continue
        row = test[method]
        method_rows.append([
            label, percentage(row["top1_recovery"]), percentage(row["top5_recovery"]),
            percentage(row["mean_pair_recall"]),
            f"{row['false_hits']}/{row['completed_negatives']}", f"{row['search_seconds']:.2f}",
        ])
        if method in indexes:
            index = indexes[method]
            work_rows.append([
                "Weighted" if method == "weighted" else "Called",
                count(index["occurrence_counts"][str(chosen["word_length"])]),
                mib(index["bytes"]), f"{index['build_seconds']:.2f}",
                f"{row['mean_seed_hits']:.1f}", f"{row['mean_gapped_dp_cells']:,.0f}",
            ])
    for key, label in (("low", "Lower"), ("middle", "Middle"), ("high", "Higher")):
        weighted = test["weighted"]["strata"]["confidence_group"][key]
        conventional = test["conventional"]["strata"]["confidence_group"][key]
        blast = test.get("map_blast", {}).get("strata", {}).get("confidence_group", {}).get(key, {})
        confidence_rows.append([
            label, str(weighted["positive_queries"]), percentage(conventional["seed_recall"]),
            percentage(weighted["seed_recall"]), percentage(conventional["top1_recovery"]),
            percentage(weighted["top1_recovery"]), percentage(blast.get("top1_recovery")),
        ])
    for key, label in noise_names.items():
        noise_rows.append([
            label, *[
                percentage(test.get(method, {}).get("strata", {}).get("noise", {})
                           .get(key, {}).get("top1_recovery"))
                for method in ("conventional", "weighted", "map_blast")
            ], *[
                percentage(summary["source_span_scoring"][method]["strata"]["noise"][key]
                           ["mean_pair_recall"])
                for method in ("map", "probabilistic")
            ],
        ])
    delta = summary["paired_top1"]["weighted_minus_conventional"]
    external_delta = summary["paired_top1"].get("weighted_minus_map_blast")
    stage = summary["anchored_pruning"]
    diagnostic = summary["hmm_matched"]
    positive = test["weighted"]["positive_queries"]
    weighted, ordinary = test["weighted"], test["conventional"]
    source_map = summary["source_span_scoring"]["map"]
    source_weighted = summary["source_span_scoring"]["probabilistic"]
    low_weighted = weighted["strata"]["confidence_group"]["low"]
    low_called = ordinary["strata"]["confidence_group"]["low"]
    same_ungapped = [
        row for row in summary["development_sweep"]
        if all(row["settings"][key] == chosen[key] for key in ("seed_rho", "x_u", "t_u"))
    ]
    original_drop = summary["starting_search"]["x_g"]
    before = next(
        (row["metrics"] for row in same_ungapped if row["settings"]["x_g"] == original_drop),
        summary["development"]["weighted"],
    )
    after = summary["development"]["weighted"]
    values = {
        "ReferenceLength": count(summary["reference_length"]),
        "DevPositive": count(dataset["query_counts"]["development"]["positive"]),
        "DevNegative": count(dataset["query_counts"]["development"]["negative"]),
        "TestPositive": count(positive),
        "TestNegative": count(test["weighted"]["negative_queries"]),
        "DevBlocks": count(len(dataset["blocks"]["development"])),
        "TestBlocks": count(len(dataset["blocks"]["test"])),
        "WordLength": count(chosen["word_length"]),
        "SeedRho": f"{chosen['seed_rho']:.2f}", "UngappedDrop": str(chosen["x_u"]),
        "UngappedGate": str(chosen["t_u"]), "GappedDrop": str(chosen["x_g"]),
        "OriginalDrop": str(original_drop),
        "DevBeforeDrop": count(before["top1_recoveries"]),
        "DevAfterDrop": count(after["top1_recoveries"]),
        "DevBeforeCells": f"{before['total_gapped_dp_cells'] / 1e6:.1f}",
        "DevAfterCells": f"{after['total_gapped_dp_cells'] / 1e6:.1f}",
        "WeightedThreshold": f"{weighted['report_cutoff']:.2f}",
        "CalledThreshold": f"{ordinary['report_cutoff']:.2f}",
        "BlastThreshold": f"{test['map_blast']['report_cutoff']:.2f}" if "map_blast" in test else "--",
        "BlastBuildSeconds": (
            f"{summary['blast']['preparation_seconds']:.2f}"
            if summary["blast"].get("status") == "complete" else "--"
        ),
        "WeightedTopOne": percentage(weighted["top1_recovery"]),
        "CalledTopOne": percentage(ordinary["top1_recovery"]),
        "BlastTopOne": percentage(test.get("map_blast", {}).get("top1_recovery")),
        "WeightedSeedRecall": percentage(weighted["seed_recall"]),
        "CalledSeedRecall": percentage(ordinary["seed_recall"]),
        "WeightedAnchorRecall": percentage(weighted["anchor_recall"]),
        "CalledAnchorRecall": percentage(ordinary["anchor_recall"]),
        "WeightedWins": count(weighted["top1_recoveries"]),
        "CalledWins": count(ordinary["top1_recoveries"]),
        "LowWeightedWins": count(low_weighted["top1_recoveries"]),
        "LowCalledWins": count(low_called["top1_recoveries"]),
        "LowQueryCount": count(low_weighted["positive_queries"]),
        "CellRatio": f"{weighted['mean_gapped_dp_cells'] / max(ordinary['mean_gapped_dp_cells'], 1):.1f}",
        "WeightedIncomplete": count(weighted["queries"] - weighted["completed"]),
        "CalledIncomplete": count(ordinary["queries"] - ordinary["completed"]),
        "SeedDelta": points(delta["difference"]),
        "SeedCILow": points(delta["interval_95"][0]), "SeedCIHigh": points(delta["interval_95"][1]),
        "ExternalDelta": points(external_delta["difference"]) if external_delta else "--",
        "ExternalCILow": points(external_delta["interval_95"][0]) if external_delta else "--",
        "ExternalCIHigh": points(external_delta["interval_95"][1]) if external_delta else "--",
        "MapPairRecall": percentage(source_map["mean_pair_recall"]),
        "ProfilePairRecall": percentage(source_weighted["mean_pair_recall"]),
        "MapPairPrecision": percentage(source_map["mean_pair_precision"]),
        "ProfilePairPrecision": percentage(source_weighted["mean_pair_precision"]),
        "DiagnosticTotal": count(diagnostic["positive_queries"]) if diagnostic else "0",
        "DiagnosticRecovered": count(diagnostic["top1_recoveries"]) if diagnostic else "0",
        "DiagnosticAttempts": count(dataset["hmm_matched_diagnostic"]["attempts"]),
        "PruningQueries": count(stage["queries"]),
        "AnchoringChanged": count(stage["anchoring_changed_score"]),
        "PruningChanged": count(stage["pruning_changed_score"]),
        "PruningCellFraction": percentage(stage["pruned_cells"] / stage["exact_cells"]),
        "PeakMiB": mib(summary["environment"]["benchmark_process_peak_rss_bytes"]),
        "PythonVersion": summary["environment"]["python"],
        "SystemName": summary["environment"]["system"],
        "MachineName": summary["environment"]["machine"],
        "MainRows": table_rows(method_rows), "ConfidenceRows": table_rows(confidence_rows),
        "NoiseRows": table_rows(noise_rows),
        "WorkRows": table_rows(work_rows),
    }
    return "\n".join(r"\newcommand{\%s}{%s}" % (name, value) for name, value in values.items())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=HERE.parent / "results/benchmark-summary.json")
    parser.add_argument("--output", type=Path, default=HERE / "report.pdf")
    args = parser.parse_args()
    summary = json.loads(args.summary.read_text(encoding="utf-8"))
    with TemporaryDirectory(prefix="probalign-paper-") as directory:
        work = Path(directory)
        shutil.copyfile(HERE / "main.tex", work / "main.tex")
        (work / "results.tex").write_text(macros(summary), encoding="utf-8")
        for _ in range(2):
            build = subprocess.run(
                ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "main.tex"],
                cwd=work, capture_output=True, text=True,
            )
            if build.returncode:
                raise SystemExit(build.stdout[-4000:] + build.stderr)
        if not re.search(r"Output written on main\.pdf \(5 pages,", build.stdout):
            raise SystemExit("the report must compile to exactly five pages")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(work / "main.pdf", args.output)
    print(args.output)


if __name__ == "__main__":
    main()
