"""Load the shared command-line and benchmark configuration."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from .model import HMMParameters
from .search import SearchParameters
from .simulate import SimulationParameters


@dataclass(frozen=True)
class Configuration:
    reference_path: Path
    confidence_path: Path
    cache_path: Path
    lengths: tuple
    build_cutoffs: dict
    index_limits: dict
    model: HMMParameters
    search: SearchParameters
    simulation: SimulationParameters

    @classmethod
    def load(cls, path: Path) -> Configuration:
        data = json.loads(path.read_text(encoding="utf-8"))
        search = SearchParameters(**data.get("search", {}))
        index = data.get("index", {})
        lengths = tuple(index.get("lengths", (search.word_length,)))
        build_rho = float(index.get("build_rho", 0.75))
        if not 0 < build_rho <= 1:
            raise ValueError("index build_rho must be in (0, 1]")
        cutoffs = index.get("build_cutoffs")
        if cutoffs is None:
            if any(type(w) is not int or w < 1 for w in lengths):
                raise ValueError("index lengths must be positive integers")
            cutoffs = {w: build_rho**w for w in lengths}
        else:
            cutoffs = {int(key): float(value) for key, value in cutoffs.items()}
        limits = {key: index[key] for key in ("max_occurrences", "max_memory_bytes") if key in index}
        if any(type(value) is not int or value <= 0 for value in limits.values()):
            raise ValueError("index resource limits must be positive integers")
        return cls(
            reference_path=(path.parent / data["reference"]).resolve(),
            confidence_path=(path.parent / data["confidence"]).resolve(),
            cache_path=(path.parent / data.get("cache", "../cache/indexes")).resolve(),
            lengths=lengths, build_cutoffs=cutoffs, index_limits=limits,
            model=HMMParameters(**data.get("model", {})), search=search,
            simulation=SimulationParameters(**data.get("simulation", {})),
        )
