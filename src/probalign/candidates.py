"""Ungapped X-drop from an indexed word to a gapped extension anchor."""

from __future__ import annotations

import math
from typing import Callable

import numpy as np

from .model import IMPOSSIBLE, M, ScoringModel


def ungapped_anchor(
    query: np.ndarray,
    model: ScoringModel,
    query_start: int,
    reference_start: int,
    word_length: int,
    drop: float,
    minimum_score: float,
    visit_pairs: Callable[[int], None],
) -> tuple[int, int] | None:
    mm = model.transitions[M][M]
    if word_length > 1 and mm == IMPOSSIBLE:
        return None
    match = model.match
    visit_pairs(word_length)
    seed = math.fsum(
        float(match[query[query_start + k], reference_start + k]) for k in range(word_length)
    )
    if seed == IMPOSSIBLE:
        return None
    if word_length > 1:
        seed += (word_length - 1) * mm

    query_length, reference_length = len(query), match.shape[1]

    def side(q: int, r: int, step: int):
        score, best, bases, best_bases = 0.0, 0.0, 0, 0
        while 0 <= q < query_length and 0 <= r < reference_length:
            visit_pairs(1)
            score += float(match[query[q], r]) + mm
            if score == IMPOSSIBLE or best - score > drop:
                break
            bases += 1
            if score > best:
                best, best_bases = score, bases
            q, r = q + step, r + step
        return best, best_bases

    left, left_bases = side(query_start - 1, reference_start - 1, -1)
    right, right_bases = side(query_start + word_length, reference_start + word_length, 1)
    if math.fsum((seed, left, right, model.finish)) < minimum_score:
        return None
    offset = (word_length + left_bases + right_bases - 1) // 2 - left_bases
    return query_start + offset, reference_start + offset
