"""Connect word lookup, ungapped extension, and pair-HMM traceback."""

from __future__ import annotations

import ctypes as ct
import math
import time

import numpy as np
from dataclasses import asdict, dataclass, replace
from typing import Callable

from . import EXPERIMENT_VERSION, __version__
from ._kernels import library
from .candidates import ungapped_anchor
from .dp import Alignment, anchored_viterbi, forward_interval
from .hits import rank_hits, render_hit
from .index import SeedIndex
from .io import Reference, base_codes, clean_dna
from .model import HMMParameters, M, path_score, scoring_model


@dataclass(frozen=True)
class SearchParameters:
    word_length: int = 11
    seed_rho: float = 0.75
    x_u: float | None = 12.0
    t_u: float | None = 16.0
    x_g: float | None = 16.0
    report_cutoff: float = 0.0
    max_hits: int = 5
    overlap: float = 0.8
    max_seed_hits: int = 100_000
    max_ungapped_pairs: int = 5_000_000
    max_dp_cells: int | None = 1_000_000

    def __post_init__(self):
        for name in ("word_length", "max_hits", "max_seed_hits", "max_ungapped_pairs"):
            value = getattr(self, name)
            if type(value) is not int or value <= 0:
                raise ValueError(f"{name} must be a positive integer")
        if self.max_dp_cells is not None and (
            type(self.max_dp_cells) is not int or not 0 < self.max_dp_cells < 2**63
        ):
            raise ValueError("max_dp_cells must be a positive signed 64-bit integer, or null")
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
    distinct_candidates: int = 0
    forward_cells: int = 0


class _SearchLimit(Exception):
    pass


# This optional hook records coordinates during the benchmark. Its return
# value is ignored and the search has no access to the ground truth.
FORWARD_SCORE = "forward_segment_log_odds_bits"
VITERBI_SCORE = "viterbi_log_odds_bits"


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
        self.transitions = np.asarray(self.model.transitions)
        self.seed_cutoff = index.search_log_cutoff(params.word_length, params.seed_rho**params.word_length)
        self.configuration = {
            "software_version": __version__, "experiment_version": EXPERIMENT_VERSION,
            "seed_mode": index.metadata["mode"], "scoring": scoring,
            "search": asdict(params), "model": asdict(model_params),
        }

    def align(
        self, identifier: str, sequence: str, *, include_strings: bool = False,
        include_forward: bool = True, observe: Observer | None = None,
        raw: bool = False,
    ) -> dict:
        sequence = clean_dna(sequence, identifier)
        encoded = base_codes(sequence)
        params = self.params
        model = self.model
        counts = SearchCounts()
        anchors, candidates = {}, {}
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
            if params.max_dp_cells is not None and counts.gapped_dp_cells >= params.max_dp_cells:
                raise _SearchLimit("dp_cell_limit")
            counts.gapped_dp_cells += 1

        def get_anchor(q, r):
            if library is None:
                return ungapped_anchor(encoded, model, q, r, w, x_ungapped,
                                       t_ungapped, spend_ungapped_pairs)
            visited, offset = ct.c_int(), ct.c_int()
            found = library.ungapped(
                encoded, len(encoded), model.match, model.match.shape[1], q, r,
                w, model.transitions[M][M], model.finish, x_ungapped, t_ungapped,
                min(2**31 - 1, params.max_ungapped_pairs - counts.ungapped_pairs),
                ct.byref(visited), ct.byref(offset),
            )
            counts.ungapped_pairs += visited.value
            if found < 0:
                raise _SearchLimit("ungapped_pair_limit")
            return (q + offset.value, r + offset.value) if found else None

        def get_alignment(q, r):
            if library is None:
                return anchored_viterbi(encoded, model, q, r, x_gapped, spend_gapped_cell)
            if model.match[encoded[q], r] == -math.inf:
                return None
            extensions = []
            for direction, size in ((-1, 1 + q + r),
                                    (1, len(encoded) + model.match.shape[1] - q - r)):
                visited, q_length, r_length = ct.c_int64(), ct.c_int(), ct.c_int()
                gain = ct.c_double()
                # A traceback cannot use more operations than the cell budget.
                remaining = -1 if params.max_dp_cells is None else params.max_dp_cells - counts.gapped_dp_cells
                ops = ct.create_string_buffer(size if remaining < 0 else min(size, remaining + 1))
                length = library.extend_with_budget(
                    encoded, len(encoded), model.match, model.match.shape[1], q, r, direction,
                    self.transitions, model.insertion, x_gapped, remaining, ct.byref(visited),
                    ct.byref(q_length), ct.byref(r_length), ct.byref(gain), ops,
                )
                counts.gapped_dp_cells += visited.value
                if length < 0:
                    raise _SearchLimit("dp_cell_limit")
                extensions.append((q_length.value, r_length.value, ops[:length].decode("ascii")))
            left, right = extensions
            return Alignment(q - left[0], q + 1 + right[0], r - left[1], r + 1 + right[1],
                             0.0, left[2][::-1] + "M" + right[2])

        try:
            for q in range(len(sequence) - w + 1):
                for r, _ in self.index.lookup(sequence[q:q + w], self.seed_cutoff):
                    if counts.seed_hits >= params.max_seed_hits:
                        raise _SearchLimit("seed_hit_limit")
                    counts.seed_hits += 1
                    if observe is not None:
                        observe("seed", "+", q, r)
                    counts.ungapped_extensions += 1
                    anchor = get_anchor(q, r)
                    if anchor is not None and anchor not in anchors:
                        anchors[anchor] = None
                        counts.passing_anchors += 1
                        if observe is not None:
                            observe("anchor", "+", *anchor)
            for q, r in anchors:
                counts.gapped_extensions += 1
                alignment = get_alignment(q, r)
                if alignment is None:
                    continue
                counts.scored_alignments += 1
                score = path_score(sequence, model, alignment.query_start,
                                   alignment.reference_start, alignment.ops, encoded=encoded)
                key = (alignment.query_start, alignment.query_end,
                       alignment.reference_start, alignment.reference_end)
                hit = render_hit(replace(alignment, score=score), sequence, self.reference.called,
                                 "+", include_strings=include_strings)
                if key in candidates and _representative_order(candidates[key]) <= _representative_order(hit):
                    continue
                candidates[key] = hit
        except _SearchLimit as limit:
            stop_reason = str(limit)

        counts.distinct_candidates = len(candidates)
        if include_forward:
            forward_started = time.perf_counter()
            for (q0, q1, r0, r1), hit in candidates.items():
                hit[FORWARD_SCORE] = forward_interval(
                    encoded, model, q0, q1, r0, r1, self.transitions,
                )
                counts.forward_cells += (q1 - q0) * (r1 - r0)
            forward_ms = (time.perf_counter() - forward_started) * 1000
        else:
            forward_ms = 0.0
        score_key = FORWARD_SCORE if include_forward else VITERBI_SCORE
        hits = list(candidates.values()) if raw else rank_hits(
            candidates.values(), params.report_cutoff, params.max_hits, params.overlap,
            score_key=score_key,
        )
        return {
            "query_id": identifier, "query_length": len(sequence),
            "status": "incomplete" if stop_reason else "complete", "stop_reason": stop_reason,
            "configuration": {**self.configuration, "ranking_score": score_key},
            "counts": asdict(counts), "forward_ms": forward_ms, "hits": hits,
        }


def _representative_order(hit):
    return -hit[VITERBI_SCORE], -hit["aligned_pair_count"], hit["cigar"]
