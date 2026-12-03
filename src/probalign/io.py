"""FASTA, confidence files, and the shared JSONL result format."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ALPHABET = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_BASE_CODES = np.full(256, -1, dtype=np.int8)
_BASE_CODES[list(ALPHABET.encode("ascii"))] = range(4)


def clean_dna(sequence: str, label: str) -> str:
    sequence = "".join(sequence.split()).upper()
    if not sequence:
        raise ValueError(f"{label} is empty")
    invalid = set(sequence) - set(ALPHABET)
    if invalid:
        raise ValueError(f"{label} contains unsupported bases: {''.join(sorted(invalid))}")
    return sequence


def base_codes(sequence: str) -> np.ndarray:
    return _BASE_CODES[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _fasta_records(lines, label: str):
    identifier = None
    parts = []
    seen = set()
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                yield identifier, clean_dna("".join(parts), f"{label}/{identifier}")
            header = line[1:].split()
            if not header:
                raise ValueError(f"{label} has a FASTA header without an identifier")
            identifier = header[0]
            if identifier in seen:
                raise ValueError(f"{label} has duplicate FASTA ID {identifier!r}")
            seen.add(identifier)
            parts = []
        elif identifier is None:
            raise ValueError(f"{label} has sequence data before a FASTA header")
        else:
            parts.append(line)
    if identifier is None:
        raise ValueError(f"{label} has no FASTA records")
    yield identifier, clean_dna("".join(parts), f"{label}/{identifier}")


def read_fasta(path: Path):
    with path.open(encoding="utf-8") as handle:
        yield from _fasta_records(handle, str(path))


@dataclass(frozen=True)
class Reference:
    called: str
    confidence: np.ndarray
    probabilities: np.ndarray

    @classmethod
    def from_calls(cls, sequence: str, confidence) -> Reference:
        called = clean_dna(sequence, "reference")
        confidence = np.array(confidence, dtype=np.float64, copy=True)
        if confidence.shape != (len(called),):
            raise ValueError(f"expected {len(called)} confidence values, got {confidence.size}")
        if not np.all(np.isfinite(confidence) & (confidence >= 0) & (confidence <= 1)):
            raise ValueError("reference confidence must contain finite values in [0, 1]")
        probabilities = np.repeat(((1 - confidence) / 3)[:, None], 4, axis=1)
        probabilities[np.arange(len(called)), base_codes(called)] = confidence
        confidence.setflags(write=False)
        probabilities.setflags(write=False)
        return cls(called, confidence, probabilities)

    def map_sequence(self) -> str:
        return np.frombuffer(ALPHABET.encode("ascii"), dtype=np.uint8)[
            self.probabilities.argmax(axis=1)
        ].tobytes().decode("ascii")

    def fingerprints(self) -> dict:
        return {
            "called_sha256": hashlib.sha256(self.called.encode("ascii")).hexdigest(),
            "confidence_sha256": hashlib.sha256(
                self.confidence.astype("<f8", copy=False).tobytes()
            ).hexdigest(),
        }


def read_reference(sequence_path: Path, confidence_path: Path) -> Reference:
    text = sequence_path.read_text(encoding="utf-8").strip()
    if text.startswith(">"):
        records = list(_fasta_records(text.splitlines(), str(sequence_path)))
        if len(records) != 1:
            raise ValueError("the reference FASTA must have exactly one sequence")
        text = records[0][1]
    tokens = confidence_path.read_text(encoding="utf-8").split()
    try:
        confidence = np.fromiter(map(float, tokens), dtype=np.float64, count=len(tokens))
    except ValueError as error:
        raise ValueError(f"{confidence_path} contains an invalid confidence value") from error
    return Reference.from_calls(text, confidence)


@contextmanager
def atomic_output(path: Path, *, binary: bool = False):
    """Commit a complete file without replacing an earlier result on failure."""
    path.parent.mkdir(parents=True, exist_ok=True)
    options = {"mode": "wb"} if binary else {"mode": "w", "encoding": "utf-8"}
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False, **options) as handle:
        temporary = Path(handle.name)
        try:
            yield handle
            handle.close()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def write_fasta(path: Path, records):
    with atomic_output(path) as handle:
        for identifier, sequence in records:
            handle.write(f">{identifier}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset:offset + 80] + "\n")


def read_jsonl(path: Path):
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                yield json.loads(line)


def write_jsonl(path: Path, records):
    with atomic_output(path) as handle:
        for record in records:
            handle.write(json.dumps(record, allow_nan=False, separators=(",", ":")) + "\n")


def write_json(path: Path, value):
    with atomic_output(path) as handle:
        json.dump(value, handle, allow_nan=False, indent=2)
        handle.write("\n")
