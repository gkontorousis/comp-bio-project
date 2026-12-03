"""Build a shared, string-keyed dictionary of contiguous reference words."""

from __future__ import annotations

import hashlib
import json
import math
import resource
import sys
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .io import ALPHABET, Reference, atomic_output

_SCHEMA = 1
_LOG_TOLERANCE = 1e-12


def peak_rss_bytes() -> int:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(rss if sys.platform == "darwin" else rss * 1024)


class IndexLimit(RuntimeError):
    """An incomplete index must never be used for search."""


def _metadata_key(reference: Reference, lengths, mode: str, build_cutoffs: dict) -> dict:
    if mode not in ("weighted", "conventional"):
        raise ValueError("index mode must be 'weighted' or 'conventional'")
    lengths = sorted(set(lengths))
    if not lengths or any(type(n) is not int or n < 1 for n in lengths):
        raise ValueError("index word lengths must be positive integers")
    if mode == "weighted":
        if set(build_cutoffs) != set(lengths):
            raise ValueError("a build cutoff is required for each configured word length")
        if any(not 0 < cutoff <= 1 for cutoff in build_cutoffs.values()):
            raise ValueError("weighted build cutoffs must be in (0, 1]")
    else:
        build_cutoffs = {}
    return {
        "schema": _SCHEMA,
        "alphabet": ALPHABET,
        "reference_length": len(reference.called),
        "input": reference.fingerprints(),
        "mode": mode,
        "lengths": lengths,
        "build_cutoffs": {str(w): build_cutoffs[w] for w in sorted(build_cutoffs)},
    }


@dataclass
class SeedIndex:
    metadata: dict
    words: np.ndarray
    offsets: np.ndarray
    positions: np.ndarray
    log_probabilities: np.ndarray

    def __post_init__(self):
        self._offsets_by_word = {
            word: slice(int(start), int(end))
            for word, start, end in zip(self.words.tolist(), self.offsets[:-1], self.offsets[1:])
        }

    def search_log_cutoff(self, word_length: int, probability: float) -> float:
        if word_length not in self.metadata["lengths"]:
            raise ValueError(f"word length {word_length} is absent from the index")
        if self.metadata["mode"] == "conventional":
            return -math.inf
        if not 0 < probability <= 1:
            raise ValueError("seed probability cutoff must be in (0, 1]")
        cutoff = math.log2(probability)
        built = math.log2(self.metadata["build_cutoffs"][str(word_length)])
        if cutoff < built - _LOG_TOLERANCE:
            raise ValueError("seed cutoff is below the build cutoff; rebuild the index")
        return cutoff

    def lookup(self, word: str, log_cutoff: float):
        where = self._offsets_by_word.get(word)
        if where is None:
            return
        positions, scores = self.positions[where], self.log_probabilities[where]
        if log_cutoff > -math.inf:
            keep = scores >= log_cutoff - _LOG_TOLERANCE
            positions, scores = positions[keep], scores[keep]
        yield from zip(positions.tolist(), scores.tolist())

    def save(self, path: Path):
        with atomic_output(path, binary=True) as handle:
            np.savez(
                handle, words=self.words, offsets=self.offsets, positions=self.positions,
                log_probabilities=self.log_probabilities,
                metadata=json.dumps(self.metadata, sort_keys=True),
            )

    @classmethod
    def load(cls, path: Path, expected: dict) -> SeedIndex:
        with np.load(path, allow_pickle=False) as archive:
            metadata = json.loads(archive["metadata"].item())
            words, offsets = archive["words"], archive["offsets"]
            positions, scores = archive["positions"], archive["log_probabilities"]
        if any(metadata.get(k) != v for k, v in expected.items()):
            raise ValueError("index metadata does not match reference and build settings")
        if (
            words.ndim != 1 or words.dtype.kind != "U" or offsets.dtype != np.int64
            or offsets.shape != (len(words) + 1,) or offsets[0] != 0
            or offsets[-1] != len(positions) or np.any(np.diff(offsets) <= 0)
            or positions.ndim != 1 or positions.dtype != np.int64
            or scores.shape != positions.shape or scores.dtype != np.float64
            or not np.all(np.isfinite(scores))
            or np.any(positions < 0) or np.any(positions >= expected["reference_length"])
        ):
            raise ValueError("index arrays are inconsistent")
        return cls(metadata, words, offsets, positions, scores)


def _word_scores(reference: Reference, lengths, cutoffs, starts):
    """Walk a shared prefix tree at each start, pruning on a score upper bound."""
    length = len(reference.called)
    lengths = [w for w in lengths if w <= length]
    if not lengths:
        return
    with np.errstate(divide="ignore"):
        log_probabilities = np.log2(reference.probabilities)
    maximum = log_probabilities.max(axis=1)
    # Express a prefix score as the penalty relative to always choosing
    # the most probable base. Every subsequent choice can only add to this penalty.
    losses = (log_probabilities - maximum[:, None]).tolist()
    best_word_score = {
        w: np.lib.stride_tricks.sliding_window_view(maximum, w).sum(axis=1).tolist()
        for w in lengths
    }
    log_cutoffs = {w: math.log2(cutoffs[w]) for w in lengths}

    def extend(prefix: str, depth: int, loss: float):
        target = targets.get(depth)
        if target is not None:
            best, minimum_loss = target
            if loss >= minimum_loss - _LOG_TOLERANCE:
                yield prefix, start, min(best + loss, 0.0)
        if loss < bound[depth + 1] - _LOG_TOLERANCE:
            return
        for base, cost in zip(ALPHABET, losses[start + depth]):
            extended_loss = loss + cost
            if extended_loss >= bound[depth + 1] - _LOG_TOLERANCE:
                yield from extend(prefix + base, depth + 1, extended_loss)

    for start in starts:
        targets = {}
        for w, maxima in best_word_score.items():
            if start < len(maxima):
                best = maxima[start]
                minimum_loss = log_cutoffs[w] - best
                if minimum_loss <= _LOG_TOLERANCE:
                    targets[w] = best, minimum_loss
        if not targets:
            continue
        # At each prefix length, keep a branch if any remaining target
        # length could qualify with an all-best suffix.
        bound = [math.inf] * (max(targets) + 2)
        for depth in range(len(bound) - 2, 0, -1):
            threshold = targets[depth][1] if depth in targets else math.inf
            bound[depth] = min(threshold, bound[depth + 1])
        yield from extend("", 0, 0.0)


def profile_index(reference: Reference, lengths, cutoffs, sample_count: int = 10_000) -> dict:
    if sample_count <= 0:
        raise ValueError("the index profile needs at least one start")
    starts = np.linspace(
        0, len(reference.called) - 1, min(sample_count, len(reference.called)), dtype=int,
    )
    summary = {
        str(w): {"sampled_starts": int(np.count_nonzero(starts <= len(reference.called) - w)),
                 "occurrences": 0, "alternative_occurrences": 0}
        for w in lengths
    }
    for word, start, _ in _word_scores(reference, lengths, cutoffs, starts):
        entry = summary[str(len(word))]
        entry["occurrences"] += 1
        entry["alternative_occurrences"] += word != reference.called[start:start + len(word)]
    for w, entry in summary.items():
        sampled = entry["sampled_starts"]
        possible_starts = max(0, len(reference.called) - int(w) + 1)
        entry["estimated_occurrences"] = (
            round(entry["occurrences"] * possible_starts / sampled) if sampled else 0
        )
    return summary


def build_index(
    reference: Reference, lengths, mode: str, build_cutoffs: dict,
    *, max_occurrences: int = 5_000_000, max_memory_bytes: int = 1 << 30,
) -> SeedIndex:
    metadata = _metadata_key(reference, lengths, mode, build_cutoffs)
    lengths = metadata["lengths"]
    length = len(reference.called)
    rss_start, started = peak_rss_bytes(), time.perf_counter()
    if mode == "weighted":
        occurrences = _word_scores(reference, lengths, build_cutoffs, range(length))
    else:
        occurrences = (
            (reference.called[start:start + w], start, 0.0)
            for start in range(length)
            for w in lengths if start + w <= length
        )
    postings = {}
    counts = dict.fromkeys(lengths, 0)
    total = 0
    for total, (word, position, score) in enumerate(occurrences, 1):
        if total > max_occurrences:
            raise IndexLimit(f"index exceeds the {max_occurrences:,}-occurrence build limit")
        if total % 8192 == 0 and peak_rss_bytes() - rss_start > max_memory_bytes:
            raise IndexLimit("index exceeds the build memory limit")
        postings.setdefault(word, []).append((position, score))
        counts[len(word)] += 1

    words = sorted(postings)
    offsets = np.empty(len(words) + 1, dtype=np.int64)
    positions = np.empty(total, dtype=np.int64)
    scores = np.empty(total, dtype=np.float64)
    cursor = 0
    for index, word in enumerate(words):
        offsets[index] = cursor
        entries = postings.pop(word)
        end = cursor + len(entries)
        positions[cursor:end], scores[cursor:end] = zip(*entries)
        cursor = end
    offsets[-1] = cursor
    packed = SeedIndex(metadata, np.asarray(words, dtype=str), offsets, positions, scores)
    memory = peak_rss_bytes() - rss_start
    if memory > max_memory_bytes:
        raise IndexLimit("index exceeds the build memory limit")
    metadata.update(
        occurrence_counts={str(w): count for w, count in counts.items()},
        positions_dtype=str(positions.dtype), scores_dtype=str(scores.dtype),
        build_seconds=time.perf_counter() - started, build_peak_rss_increase_bytes=memory,
    )
    return packed


def cached_index(cache: Path, reference: Reference, lengths, mode, build_cutoffs, **limits):
    expected = _metadata_key(reference, lengths, mode, build_cutoffs)
    key = hashlib.sha256(json.dumps(expected, sort_keys=True).encode()).hexdigest()[:20]
    path = cache / f"{mode}-{key}.npz"
    if path.exists():
        try:
            return SeedIndex.load(path, expected), path
        except (ValueError, OSError, KeyError, EOFError, zipfile.BadZipFile):
            pass  # A corrupt or stale cache can be replaced by a complete build.
    index = build_index(reference, lengths, mode, build_cutoffs, **limits)
    index.save(path)
    return index, path
