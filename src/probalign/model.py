"""Conditional pair-HMM scores in log-odds bits."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .io import Reference, base_codes

M, I, D = range(3)
STATES = (M, I, D)
OPERATIONS = "MID"
CONSUMES = ((1, 1), (1, 0), (0, 1))
IMPOSSIBLE = -math.inf


@dataclass(frozen=True)
class HMMParameters:
    epsilon: float = 0.02
    alpha_i: float = 0.005
    alpha_d: float = 0.005
    beta_i: float = 0.30
    beta_d: float = 0.30
    omega: float = 0.01
    eta: float | None = None
    background: str = "reference"
    r: float | None = None

    def __post_init__(self):
        for name in ("epsilon", "alpha_i", "alpha_d", "beta_i", "beta_d", "omega"):
            value = getattr(self, name)
            if not 0 <= value <= 1:
                raise ValueError(f"{name} must be a probability in [0, 1]")
        if self.r is None and self.eta is None:
            object.__setattr__(self, "r", 0.99)
        if self.r is not None and self.eta is not None:
            raise ValueError("specify either r or legacy eta")
        for name in ("r", "eta"):
            value = getattr(self, name)
            if value is not None and not 0 < value < 1:
                raise ValueError(f"{name} must be in (0, 1)")
        if self.omega == 0:
            raise ValueError("omega must be positive")
        if self.beta_i == 1 or self.beta_d == 1:
            raise ValueError("gap extension probabilities must be less than 1")
        if self.alpha_i + self.alpha_d + self.omega > 1:
            raise ValueError("match-state gap opening and termination probabilities sum to more than 1")
        if self.background not in ("reference", "uniform"):
            raise ValueError("background must be 'reference' or 'uniform'")

    def transitions(self) -> tuple:
        return (
            (1 - (self.alpha_i + self.alpha_d + self.omega), self.alpha_i, self.alpha_d),
            (1 - self.beta_i, self.beta_i, 0.0),
            (1 - self.beta_d, 0.0, self.beta_d),
        )


@dataclass(frozen=True)
class ScoringModel:
    # Shape (4, reference_length), so a query base selects a contiguous row.
    match: np.ndarray
    insertion: float
    finish: float
    transitions: tuple
    background: np.ndarray

    def interval(self, start: int, end: int) -> ScoringModel:
        return ScoringModel(
            self.match[:, start:end], self.insertion, self.finish, self.transitions,
            self.background,
        )


def scoring_model(
    reference: Reference, params: HMMParameters, mode: str = "probabilistic",
) -> ScoringModel:
    if params.background == "reference":
        background = reference.probabilities.mean(axis=0)
    else:
        background = np.full(4, 0.25)
    if np.any(background <= 0):
        raise ValueError("background probabilities must be positive; use a uniform background")
    if mode == "probabilistic":
        profile = reference.probabilities
    elif mode == "map":
        profile = np.eye(4)[reference.probabilities.argmax(axis=1)]
    else:
        raise ValueError("scoring mode must be 'probabilistic' or 'map'")
    emissions = profile * (1 - params.epsilon) + (1 - profile) * (params.epsilon / 3)
    if params.eta is not None:
        # Legacy null conditions on one initial emission.
        continuation = math.log2(1 - params.eta)
        finish = math.log2(params.omega) + continuation - math.log2(params.eta)
    else:
        # Eddy's null charges one continuation for every query base.
        continuation = math.log2(params.r)
        finish = math.log2(params.omega) - math.log2(1 - params.r)
    with np.errstate(divide="ignore"):
        match = np.ascontiguousarray((np.log2(emissions / background) - continuation).T)
    transitions = tuple(
        tuple(math.log2(prob) if prob else IMPOSSIBLE for prob in row)
        for row in params.transitions()
    )
    return ScoringModel(match, -continuation, finish, transitions, background)


def path_score(
    query: str, model: ScoringModel, query_start: int, reference_start: int, ops: str, *, encoded=None,
) -> float:
    """Score the reported path independently of the dynamic program."""
    if not ops or ops[0] != "M" or ops[-1] != "M":
        raise ValueError("an alignment path must begin and end in M")
    if encoded is None:
        encoded = base_codes(query)
    q, r = query_start, reference_start
    terms = [model.finish]
    previous = None
    for op in ops:
        state = OPERATIONS.index(op)
        if previous is not None:
            terms.append(model.transitions[previous][state])
        if state == M:
            terms.append(float(model.match[encoded[q], r]))
        elif state == I:
            terms.append(model.insertion)
        consume_query, consume_reference = CONSUMES[state]
        q += consume_query
        r += consume_reference
        previous = state
    return math.fsum(terms)
