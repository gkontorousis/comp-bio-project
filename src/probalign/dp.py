"""Exact local and seed-anchored pair-HMM dynamic programming."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable

import numpy as np

from ._kernels import library
from .io import base_codes
from .model import CONSUMES, D, I, IMPOSSIBLE, M, OPERATIONS, ScoringModel

_START = 3
_EMPTY = (IMPOSSIBLE,) * 3


@dataclass(frozen=True)
class Alignment:
    query_start: int
    query_end: int
    reference_start: int
    reference_end: int
    score: float
    ops: str


def _diagonals(query_length: int, reference_length: int):
    for diagonal in range(2, query_length + reference_length + 1):
        query = np.arange(max(1, diagonal - reference_length), min(query_length, diagonal - 1) + 1)
        yield query, diagonal - query


def _dense_matrices(encoded, model: ScoringModel, *, local: bool, forward: bool = False):
    """The cells store scores for consumed prefixes, with emissions included."""
    n, length = len(encoded), model.match.shape[1]
    scores = np.full((3, n + 1, length + 1), IMPOSSIBLE)
    previous = None if forward else np.full(scores.shape, _START, dtype=np.int8)
    transitions = np.asarray(model.transitions)
    for q, r in _diagonals(n, length):
        to_match = scores[:, q - 1, r - 1] + transitions[:, M, None]
        # A local core can start anywhere. A fixed core starts at (1, 1).
        start = np.zeros(len(q)) if local else np.where((q == 1) & (r == 1), 0.0, IMPOSSIBLE)
        to_match = np.vstack((to_match, start))
        to_insert = np.stack((
            scores[M, q - 1, r] + transitions[M, I],
            scores[I, q - 1, r] + transitions[I, I],
        ))
        to_delete = np.stack((
            scores[M, q, r - 1] + transitions[M, D],
            scores[D, q, r - 1] + transitions[D, D],
        ))
        choices = (to_match, to_insert, to_delete)
        emissions = (model.match[encoded[q - 1], r - 1], model.insertion, 0.0)
        predecessors = ((M, I, D, _START), (M, I), (M, D))
        for state, (candidates, emission, states) in enumerate(zip(choices, emissions, predecessors)):
            if forward:
                scores[state, q, r] = np.logaddexp2.reduce(candidates, axis=0) + emission
            else:
                selection = np.argmax(candidates, axis=0)
                scores[state, q, r] = candidates[selection, np.arange(len(q))] + emission
                previous[state, q, r] = np.asarray(states)[selection]
    return scores, previous


def exact_viterbi(query: str, model: ScoringModel, *, local: bool = True) -> Alignment | None:
    """Maximize the score anywhere, or between the endpoints of both slices."""
    scores, previous = _dense_matrices(base_codes(query), model, local=local)
    if local:
        q, r = np.unravel_index(np.argmax(scores[M]), scores[M].shape)
    else:
        q, r = scores[M].shape[0] - 1, scores[M].shape[1] - 1
    score = float(scores[M, q, r])
    if score == IMPOSSIBLE:
        return None
    query_end, reference_end = int(q), int(r)
    ops = []
    state = M
    while state != _START:
        ops.append(OPERATIONS[state])
        predecessor = previous[state, q, r]
        dq, dr = CONSUMES[state]
        q, r = q - dq, r - dr
        state = predecessor
    return Alignment(int(q), query_end, int(r), reference_end, score + model.finish,
                     "".join(reversed(ops)))


def fixed_forward(query: str, model: ScoringModel) -> float:
    """Sum fixed-endpoint paths with storage linear in the reference span."""
    return forward_interval(base_codes(query), model, 0, len(query), 0, model.match.shape[1])


def forward_interval(encoded, model, q_start, q_end, r_start, r_end, transitions=None):
    n, m = q_end - q_start, r_end - r_start
    if n == 0 or m == 0:
        return IMPOSSIBLE
    if library is not None:
        match = np.ascontiguousarray(model.match)
        if transitions is None:
            transitions = np.asarray(model.transitions)
        return library.forward(encoded[q_start:q_end], n, match, match.shape[1],
                               r_start, m, transitions, model.insertion) + model.finish

    # At a consumed-prefix coordinate, all predecessors are on the preceding
    # two antidiagonals. Use the reference coordinate as the buffer index.
    trans = np.asarray(model.transitions)
    older, previous, current = np.full((3, 3, m + 2), IMPOSSIBLE)
    first, last = 1, 0
    for q, r in _diagonals(n, m):
        current[:, first:last + 1] = IMPOSSIBLE
        lo, hi = r[-1], r[0]
        incoming = older[:, r - 1] + trans[:, M, None]
        to_match = np.logaddexp2.reduce(incoming, axis=0)
        if q[0] == r[0] == 1:
            to_match[0] = 0.0
        current[M, r] = to_match + model.match[encoded[q_start + q - 1], r_start + r - 1]
        current[I, r] = model.insertion + np.logaddexp2(
            previous[M, r] + trans[M, I], previous[I, r] + trans[I, I],
        )
        current[D, r] = np.logaddexp2(
            previous[M, r - 1] + trans[M, D], previous[D, r - 1] + trans[D, D],
        )
        # Reset the old third buffer when it is next reused.
        older, previous, current = previous, current, older
        first, last = max(1, lo - 3), min(m, hi + 3)
    return float(previous[M, m]) + model.finish


@dataclass(frozen=True)
class _Extension:
    gain: float
    query_bases: int
    reference_bases: int
    ops: str


def _extend(
    encoded: np.ndarray,
    model: ScoringModel,
    anchor_query: int,
    anchor_reference: int,
    direction: int,
    drop: float,
    visit_cell: Callable[[], None] | None,
) -> _Extension:
    # Coordinates count how many bases on each side of the anchor we've added.
    # On the left, visit predecessor states but charge the original forward
    # transition. The anchor's emission is excluded from both extensions.
    if direction == 1:
        max_query = len(encoded) - anchor_query - 1
        max_reference = model.match.shape[1] - anchor_reference - 1
        transitions = model.transitions
    else:
        max_query, max_reference = anchor_query, anchor_reference
        transitions = tuple(zip(*model.transitions))
    mm, mi, md = transitions[M]
    im, ii, _ = transitions[I]
    dm, _, dd = transitions[D]
    previous = {0: (0.0, IMPOSSIBLE, IMPOSSIBLE)}
    two_back = {}
    traceback = {}
    best_score, best_query, best_reference = 0.0, 0, 0
    distance = 0
    match = model.match
    insertion = model.insertion
    while previous or two_back:
        distance += 1
        candidates = set(previous)
        candidates.update(q + 1 for q in previous)
        candidates.update(q + 1 for q in two_back)
        current = {}
        for q in sorted(candidates):
            r = distance - q
            if not 0 <= q <= max_query or not 0 <= r <= max_reference:
                continue
            match_source = two_back.get(q - 1, _EMPTY) if q and r else _EMPTY
            insert_source = previous.get(q - 1, _EMPTY) if q else _EMPTY
            delete_source = previous.get(q, _EMPTY) if r else _EMPTY
            if match_source is insert_source is delete_source is _EMPTY:
                continue
            if visit_cell is not None:
                visit_cell()

            match_paths = (match_source[M] + mm, match_source[I] + im, match_source[D] + dm)
            best_match = max(match_paths)
            match_from = match_paths.index(best_match)
            if best_match > IMPOSSIBLE:
                best_match += float(match[encoded[anchor_query + direction * q],
                                          anchor_reference + direction * r])
            if best_match > best_score:
                best_score, best_query, best_reference = best_match, q, r
            cutoff = best_score - drop
            from_match, from_insert = insert_source[M] + mi, insert_source[I] + ii
            best_insert = max(from_match, from_insert) + insertion
            insert_from = M if from_match >= from_insert else I
            from_match, from_delete = delete_source[M] + md, delete_source[D] + dd
            best_delete = max(from_match, from_delete)
            delete_from = M if from_match >= from_delete else D
            cell = tuple(score if score >= cutoff else IMPOSSIBLE
                         for score in (best_match, best_insert, best_delete))
            if max(cell) > IMPOSSIBLE:
                current[q] = cell
                traceback[q, r] = match_from, insert_from, delete_from
        previous, two_back = current, previous

    ops = []
    q, r, state = best_query, best_reference, M
    while q or r:
        ops.append(OPERATIONS[state])
        predecessor = traceback[q, r][state]
        dq, dr = CONSUMES[state]
        q, r, state = q - dq, r - dr, predecessor
    return _Extension(best_score, best_query, best_reference, "".join(reversed(ops)))


def anchored_viterbi(
    encoded: np.ndarray,
    model: ScoringModel,
    anchor_query: int,
    anchor_reference: int,
    drop: float = math.inf,
    visit_cell: Callable[[], None] | None = None,
) -> Alignment | None:
    """Find a path through an aligned pair, optionally pruning by X-drop."""
    match = float(model.match[encoded[anchor_query], anchor_reference])
    if match == IMPOSSIBLE:
        return None
    left = _extend(encoded, model, anchor_query, anchor_reference, -1, drop, visit_cell)
    right = _extend(encoded, model, anchor_query, anchor_reference, 1, drop, visit_cell)
    return Alignment(
        anchor_query - left.query_bases, anchor_query + right.query_bases + 1,
        anchor_reference - left.reference_bases, anchor_reference + right.reference_bases + 1,
        math.fsum((left.gain, match, right.gain, model.finish)),
        left.ops[::-1] + "M" + right.ops,
    )
