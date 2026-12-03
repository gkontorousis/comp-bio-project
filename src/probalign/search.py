"""Connect word lookup, ungapped extension, and pair-HMM traceback."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, replace
from typing import Callable

from .candidates import ungapped_anchor
from .dp import anchored_viterbi, fixed_forward
from .hits import rank_hits, render_hit
from .index import SeedIndex
from .io import Reference, base_codes, clean_dna, reverse_complement
from .model import HMMParameters, path_score, scoring_model


@dataclass(frozen=True)
class SearchParameters:
    word_length: int = 11
    seed_rho: float = 0.80
    x_u: float | None = 8.0
    t_u: float | None = 12.0
    x_g: float | None = 12.0
    report_cutoff: float = 0.0
    max_hits: int = 5
    overlap: float = 0.8
    max_seed_hits: int = 100_000
    max_ungapped_pairs: int = 5_000_000
    max_dp_cells: int = 1_000_000

    def __post_init__(self):
        for name in ("word_length", "max_hits", "max_seed_hits", "max_ungapped_pairs", "max_dp_cells"):
            value = getattr(self, name)
            if type(value) is not int or value <= 0:
                raise ValueError(f"{name} must be a positive integer")
        if not 0 < self.seed_rho <= 1 or not 0 < self.overlap <= 1:
            raise ValueError("seed_rho and overlap must be in (0, 1]")
        for name in ("x_u", "x_g"):
            value = getattr(self, name)
            if value is not None and (not math.isfinite(value) or value < 0):
                raise ValueError(f"{name} must be finite and nonnegative, or null")
        if not math.isfinite(self.report_cutoff) or (
            self.t_u is not None and not math.isfinite(self.t_u)
        ):
            raise ValueError("report_cutoff and any t_u must be finite")


@dataclass
class SearchCounts:
    seed_hits: int = 0
    ungapped_extensions: int = 0
    ungapped_pairs: int = 0
    passing_anchors: int = 0
    gapped_extensions: int = 0
    gapped_dp_cells: int = 0
    scored_alignments: int = 0


class _SearchLimit(Exception):
    pass


# This optional hook records coordinates during the benchmark. Its return
# value is ignored and the search has no access to the ground truth.
Observer = Callable[[str, str, int, int], None]


class Searcher:
    def __init__(
        self, reference: Reference, index: SeedIndex, params: SearchParameters,
        model_params: HMMParameters, scoring: str = "probabilistic",
    ):
        self.reference = reference
        self.params = params
        self.index = index
        self.model = scoring_model(reference, model_params, scoring)
        self.seed_cutoff = index.search_log_cutoff(params.word_length, params.seed_rho**params.word_length)
        self.configuration = {
            "seed_mode": index.metadata["mode"], "scoring": scoring,
            "search": asdict(params), "model": asdict(model_params),
        }

    def align(
        self, identifier: str, sequence: str, *, include_strings: bool = False,
        include_forward: bool = False, observe: Observer | None = None,
    ) -> dict:
        sequence = clean_dna(sequence, identifier)
        params = self.params
        counts = SearchCounts()
        hits = []
        stop_reason = None
        w = params.word_length
        x_ungapped = math.inf if params.x_u is None else params.x_u
        x_gapped = math.inf if params.x_g is None else params.x_g
        t_ungapped = -math.inf if params.t_u is None else params.t_u

        def spend_ungapped_pairs(amount: int):
            if counts.ungapped_pairs + amount > params.max_ungapped_pairs:
                raise _SearchLimit("ungapped_pair_limit")
            counts.ungapped_pairs += amount

        def spend_gapped_cell():
            if counts.gapped_dp_cells >= params.max_dp_cells:
                raise _SearchLimit("dp_cell_limit")
            counts.gapped_dp_cells += 1

        try:
            for strand, query in (("+", sequence), ("-", reverse_complement(sequence))):
                encoded = base_codes(query)
                anchors = {}
                for q in range(len(query) - w + 1):
                    for r, _ in self.index.lookup(query[q:q + w], self.seed_cutoff):
                        if counts.seed_hits >= params.max_seed_hits:
                            raise _SearchLimit("seed_hit_limit")
                        counts.seed_hits += 1
                        if observe is not None:
                            observe("seed", strand, q, r)
                        counts.ungapped_extensions += 1
                        anchor = ungapped_anchor(
                            encoded, self.model, q, r, w, x_ungapped, t_ungapped,
                            spend_ungapped_pairs,
                        )
                        if anchor is not None and anchor not in anchors:
                            anchors[anchor] = None
                            counts.passing_anchors += 1
                            if observe is not None:
                                observe("anchor", strand, *anchor)
                for q, r in anchors:
                    counts.gapped_extensions += 1
                    alignment = anchored_viterbi(
                        encoded, self.model, q, r, x_gapped, spend_gapped_cell,
                    )
                    if alignment is not None:
                        counts.scored_alignments += 1
                        # Recompute in reference traversal order, independent of
                        # the choice of anchor and the two extension directions.
                        score = path_score(
                            query, self.model, alignment.query_start,
                            alignment.reference_start, alignment.ops,
                        )
                        if score >= params.report_cutoff:
                            hits.append(render_hit(
                                replace(alignment, score=score), query,
                                self.reference.called, strand, include_strings=include_strings,
                            ))
        except _SearchLimit as limit:
            stop_reason = str(limit)

        hits = rank_hits(hits, params.report_cutoff, params.max_hits, params.overlap)
        if include_forward:
            for hit in hits:
                segment = sequence[hit["query_start"]:hit["query_end"]]
                if hit["strand"] == "-":
                    segment = reverse_complement(segment)
                reference_length = hit["reference_end"] - hit["reference_start"]
                if len(segment) * reference_length > params.max_dp_cells:
                    hit["forward_status"] = "dp_cell_limit"
                    continue
                interval = self.model.interval(hit["reference_start"], hit["reference_end"])
                hit["forward_segment_log_odds_bits"] = fixed_forward(segment, interval)
        return {
            "query_id": identifier, "query_length": len(sequence),
            "status": "incomplete" if stop_reason else "complete", "stop_reason": stop_reason,
            "configuration": self.configuration, "counts": asdict(counts), "hits": hits,
        }
