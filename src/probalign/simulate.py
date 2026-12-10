"""Generate paired evaluation sets and explicit alignment truth."""

from __future__ import annotations

import random
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from . import EXPERIMENT_VERSION, __version__
from .io import ALPHABET, Reference, reverse_complement, write_fasta, write_json, write_jsonl
from .model import D, I, M, HMMParameters, scoring_model

_NOISE = (
    ("none", 0.0, 0.0, 0),
    ("moderate", 0.05, 0.01, 1),
    ("stress", 0.10, 0.02, 3),
)
_CONFIDENCE = ("low", "middle", "high")
_ALPHABET_BYTES = np.frombuffer(ALPHABET.encode("ascii"), dtype=np.uint8)


@dataclass(frozen=True)
class SimulationParameters:
    seed: int = 561
    block_size: int = 20_000
    spans: tuple[int, ...] = (100, 500, 1000, 5000, 10000)
    development_per_group: int = 10
    test_per_group: int = 20
    controls_per_span: int = 200
    diagnostic_queries: int = 0

    def __post_init__(self):
        object.__setattr__(self, "spans", tuple(self.spans))
        if not self.spans or any(type(w) is not int or w < 1 for w in self.spans):
            raise ValueError("simulation spans must be positive integers")
        if len(set(self.spans)) != len(self.spans):
            raise ValueError("simulation spans must be unique")
        for name in ("block_size", "development_per_group", "test_per_group", "controls_per_span"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if self.block_size < max(self.spans):
            raise ValueError("simulation blocks must be at least as long as the largest span")
        for name in ("seed", "diagnostic_queries"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 0:
                raise ValueError(f"{name} must be a nonnegative integer")


def _new_seed(rng) -> int:
    return int(rng.integers(0, np.iinfo(np.int64).max))


def _encode_letters(indices) -> str:
    return _ALPHABET_BYTES[indices].tobytes().decode("ascii")


def _draw_probabilities(rng, probabilities: np.ndarray) -> np.ndarray:
    cumulative = probabilities.cumsum(axis=1)[:, :3]
    return np.count_nonzero(rng.random(len(probabilities))[:, None] >= cumulative, axis=1)


def _substitute(rng, nucleotide: int) -> int:
    other = int(rng.integers(3))
    return other + (other >= nucleotide)


def _fixed_query(reference, start, span, substitution, indel, gap_length, seed):
    rng = np.random.default_rng(seed)
    while True:
        latent = _draw_probabilities(rng, reference.probabilities[start:start + span])
        observed, mapping, ops = [], [], []
        offset = 0
        while offset < span:
            nucleotide = int(latent[offset])
            choice = rng.random()
            if choice < substitution:
                nucleotide = _substitute(rng, nucleotide)
            elif choice < substitution + indel:
                if rng.random() < 0.5:
                    observed.extend(rng.integers(4, size=gap_length))
                    mapping.extend([None] * gap_length)
                    ops.append("I" * gap_length)
                elif offset + gap_length <= span:
                    ops.append("D" * gap_length)
                    offset += gap_length
                    continue
            observed.append(nucleotide)
            mapping.append(start + offset)
            ops.append("M")
            offset += 1
        if observed:
            return _encode_letters(observed), mapping, "".join(ops), _encode_letters(latent)


def _eligible_starts(reference_length, blocks, block_size, span):
    return np.concatenate([
        np.arange(block * block_size, min((block + 1) * block_size, reference_length) - span + 1)
        for block in blocks
    ])


def generate_benchmark(
    reference: Reference, hmm: HMMParameters, params: SimulationParameters, output: Path,
    *, diagnostic_min_length: int = 11, split_names=("development", "test"),
    test_counts_by_span=None, sampling_seed=None, excluded_test_starts=None,
) -> dict:
    block_count = (len(reference.called) + params.block_size - 1) // params.block_size
    if block_count < 3:
        raise ValueError("simulation needs at least three source blocks")
    order = list(range(block_count))
    random.Random(params.seed).shuffle(order)
    boundary = block_count // 3
    blocks = {"development": order[:boundary], "test": order[boundary:]}
    sampling_seed = params.seed if sampling_seed is None else sampling_seed
    rng = np.random.default_rng(np.random.SeedSequence([sampling_seed, 1]))
    prefix = np.concatenate(([0.0], np.cumsum(reference.confidence, dtype=np.longdouble)))
    background = scoring_model(reference, hmm).background
    positive = {split: [] for split in split_names}
    terciles, confidence_profile = {}, {}

    for span in params.spans:
        starts = {
            split: _eligible_starts(len(reference.called), ids, params.block_size, span)
            for split, ids in blocks.items()
        }
        means = {
            split: np.round((prefix[pool + span] - prefix[pool]) / span, 12).astype(float)
            for split, pool in starts.items()
        }
        sorted_dev = np.sort(means["development"])
        if not len(sorted_dev):
            raise ValueError(f"no development windows for span {span}")
        last = len(sorted_dev) - 1
        cuts = sorted_dev[[last // 3, 2 * last // 3]]
        terciles[str(span)] = cuts.tolist()
        confidence_profile[str(span)] = {}
        for split in split_names:
            pool = starts[split]
            count = (params.development_per_group if split == "development"
                     else (test_counts_by_span or {}).get(span, params.test_per_group))
            groups = np.searchsorted(cuts, means[split], side="right")
            confidence_profile[str(span)][split] = {}
            for group, name in enumerate(_CONFIDENCE):
                eligible = pool[groups == group]
                eligible_means = means[split][groups == group]
                if not len(eligible):
                    raise ValueError(f"not enough {split} starts for span {span}, confidence {name}")
                eligible_blocks = eligible // params.block_size
                eligible_summary = _confidence_summary(eligible_means, eligible_blocks)
                if split == "test" and excluded_test_starts:
                    excluded = excluded_test_starts.get(span, ())
                    eligible = eligible[~np.isin(eligible, list(excluded))]
                    eligible_blocks = eligible // params.block_size
                if len(eligible) < count:
                    raise ValueError(f"not enough {split} starts for span {span}, confidence {name}")
                by_block = {
                    block: rng.permutation(eligible[eligible_blocks == block]).tolist()
                    for block in np.unique(eligible_blocks)
                }
                selected = []
                while len(selected) < count:
                    for block in rng.permutation(list(by_block)):
                        selected.append(by_block[block].pop())
                        if not by_block[block]:
                            del by_block[block]
                        if len(selected) == count:
                            break
                sampled = np.round((prefix[np.asarray(selected) + span] - prefix[selected]) / span,
                                   12).astype(float)
                confidence_profile[str(span)][split][name] = {
                    "eligible": eligible_summary,
                    "sampled": _confidence_summary(sampled, np.asarray(selected) // params.block_size),
                }
                for noise, substitution, indel, gap_length in _NOISE:
                    for ordinal, start in enumerate(selected):
                        seed = _new_seed(rng)
                        sequence, mapping, ops, latent = _fixed_query(
                            reference, start, span, substitution, indel, gap_length, seed,
                        )
                        strand = "+"
                        identifier = f"{split}-{span}-{name}-{noise}-{ordinal + 1:02d}"
                        positive[split].append((identifier, sequence, {
                            "query_id": identifier, "query_length": len(sequence), "kind": "positive",
                            "source_start": start, "source_end": start + span, "source_span": span,
                            "source_block": start // params.block_size, "strand": strand,
                            "noise": noise, "confidence_group": name,
                            "mean_confidence": float((prefix[start + span] - prefix[start]) / span),
                            "query_to_reference": mapping, "source_orientation_ops": ops,
                            "latent_source": latent, "rng_seed": seed,
                        }))

    split_counts = {}
    for split, records in positive.items():
        controls = []
        for span in params.spans:
            matched_lengths = [len(seq) for _, seq, truth in records if truth["source_span"] == span]
            for index in range(params.controls_per_span):
                size = int(rng.choice(matched_lengths))
                seed = _new_seed(rng)
                control_rng = np.random.default_rng(seed)
                sequence = _encode_letters(control_rng.choice(4, size=size, p=background))
                identifier = f"{split}-{span}-control-{index + 1:03d}"
                controls.append((identifier, sequence, {
                    "query_id": identifier, "query_length": size, "kind": "negative",
                    "source_span": span, "rng_seed": seed,
                }))
        _write_set(output, split, records + controls)
        split_counts[split] = {"positive": len(records), "negative": len(controls)}

    diagnostic = _diagnostic(
        reference, hmm, params, blocks["development"], background, output, diagnostic_min_length,
    )
    metadata = {
        "software_version": __version__, "experiment_version": EXPERIMENT_VERSION,
        "sampling_seed": sampling_seed,
        "settings": asdict(params), "reference": reference.fingerprints(), "model": asdict(hmm),
        "blocks": blocks, "confidence_profile": confidence_profile,
        "development_confidence_terciles": terciles, "query_counts": split_counts,
        "hmm_matched_diagnostic": diagnostic,
    }
    write_json(output / "manifest.json", metadata)
    return metadata


def _confidence_summary(means, blocks):
    return {"count": len(means), "blocks": len(np.unique(blocks)),
            "quartiles": np.quantile(means, [.25, .5, .75]).tolist()}


def _write_set(output, label, records):
    write_fasta(output / f"{label}.fa", ((name, sequence) for name, sequence, _ in records))
    write_jsonl(output / f"{label}.truth.jsonl", (truth for _, _, truth in records))


def _diagnostic(reference, hmm, params, blocks, background, output, minimum_length):
    rng = np.random.default_rng(np.random.SeedSequence([params.seed, 2]))
    transitions = np.column_stack((hmm.transitions(), [hmm.omega, 0, 0])).cumsum(axis=1)
    transitions[:, -1] = 1.0
    maximum_length = 200
    if params.diagnostic_queries and minimum_length > maximum_length:
        raise ValueError("diagnostic minimum length must be at most 200")
    result, counts = [], {"boundary": 0, "length": 0, "accepted": 0}
    attempts = 0
    while len(result) < params.diagnostic_queries:
        if attempts >= max(1000, 200 * params.diagnostic_queries):
            raise ValueError("could not generate enough HMM-matched queries in the length range")
        attempts += 1
        seed = _new_seed(rng)
        query_rng = np.random.default_rng(seed)
        block = int(query_rng.choice(blocks))
        boundary = min((block + 1) * params.block_size, len(reference.called))
        start = int(query_rng.integers(block * params.block_size, boundary))
        position, state = start, M
        sequence, mapping, ops, latent = [], [], [], []
        while state != 3:
            if state != I and position == boundary:
                counts["boundary"] += 1
                break
            if state != I:
                base = int(query_rng.choice(4, p=reference.probabilities[position]))
                latent.append(base)
            if state == M:
                observed = _substitute(query_rng, base) if query_rng.random() < hmm.epsilon else base
                sequence.append(observed)
                mapping.append(position)
                ops.append("M")
            elif state == I:
                sequence.append(int(query_rng.choice(4, p=background)))
                mapping.append(None)
                ops.append("I")
            else:
                ops.append("D")
            position += state != I
            if len(sequence) > maximum_length:
                counts["length"] += 1
                break
            state = int(np.searchsorted(transitions[state], query_rng.random(), side="right"))
        else:
            if len(sequence) < minimum_length:
                counts["length"] += 1
                continue
            observed = _encode_letters(sequence)
            strand = "-" if len(result) % 2 else "+"
            if strand == "-":
                observed, mapping = reverse_complement(observed), mapping[::-1]
            identifier = f"hmm-{len(result) + 1:03d}"
            result.append((identifier, observed, {
                "query_id": identifier, "query_length": len(observed), "kind": "positive",
                "source_start": start, "source_end": position, "source_span": position - start,
                "source_block": block, "strand": strand, "noise": "hmm_matched",
                "query_to_reference": mapping, "source_orientation_ops": "".join(ops),
                "latent_source": _encode_letters(latent), "rng_seed": seed,
            }))
            counts["accepted"] += 1
    _write_set(output, "hmm", result)
    return {
        "attempts": attempts, "outcomes": counts,
        "acceptance_rate": len(result) / attempts if attempts else None,
    }
