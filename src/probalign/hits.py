"""Alignment serialization and a shared rank/overlap policy."""

from __future__ import annotations

import re
from itertools import groupby

from .dp import Alignment

_CIGAR_RUN = re.compile(r"([1-9]\d*)([MID])")


def cigar_runs(cigar: str):
    offset = 0
    for match in _CIGAR_RUN.finditer(cigar):
        if match.start() != offset:
            raise ValueError(f"unsupported CIGAR {cigar!r}")
        offset = match.end()
        yield int(match[1]), match[2]
    if not offset or offset != len(cigar):
        raise ValueError(f"unsupported CIGAR {cigar!r}")


def aligned_pairs(hit: dict):
    """Yield original query coordinates and forward reference coordinates."""
    step = 1 if hit["strand"] == "+" else -1
    q = hit["query_start"] if step == 1 else hit["query_end"] - 1
    r = hit["reference_start"]
    for count, op in cigar_runs(hit["cigar"]):
        if op == "M":
            for offset in range(count):
                yield q + offset * step, r + offset
        if op != "D":
            q += count * step
        if op != "I":
            r += count


def render_hit(
    alignment: Alignment, oriented_query: str, called: str, strand: str,
    *, include_strings: bool = False, score_key: str = "viterbi_log_odds_bits",
) -> dict:
    runs = [(op, sum(1 for _ in group)) for op, group in groupby(alignment.ops)]
    cigar = "".join(f"{count}{op}" for op, count in runs)
    q, r = alignment.query_start, alignment.reference_start
    matched_calls, query_parts, reference_parts = 0, [], []
    for op, count in runs:
        query_bases = oriented_query[q:q + count] if op != "D" else "-" * count
        reference_bases = called[r:r + count] if op != "I" else "-" * count
        if op == "M":
            matched_calls += sum(a == b for a, b in zip(query_bases, reference_bases))
        if include_strings:
            query_parts.append(query_bases)
            reference_parts.append(reference_bases)
        if op != "D":
            q += count
        if op != "I":
            r += count
    if (q, r) != (alignment.query_end, alignment.reference_end):
        raise ValueError("traceback does not match the alignment endpoints")
    query_start, query_end = alignment.query_start, alignment.query_end
    if strand == "-":
        query_start, query_end = len(oriented_query) - query_end, len(oriented_query) - query_start
    columns = len(alignment.ops)
    hit = {
        "strand": strand, "query_start": query_start, "query_end": query_end,
        "reference_start": alignment.reference_start, "reference_end": alignment.reference_end,
        score_key: alignment.score, "cigar": cigar, "alignment_length": columns,
        "query_coverage": (query_end - query_start) / len(oriented_query),
        "aligned_pair_count": alignment.ops.count("M"),
        "inserted_bases": alignment.ops.count("I"), "deleted_bases": alignment.ops.count("D"),
        "gap_openings": sum(op != "M" for op, _ in runs),
        "identity_against_calls": matched_calls / columns,
    }
    if include_strings:
        hit.update(aligned_query="".join(query_parts), aligned_reference="".join(reference_parts))
    return hit


def rank_hits(
    hits, cutoff: float, limit: int, overlap: float = 0.8,
    *, score_key: str = "viterbi_log_odds_bits",
) -> list[dict]:
    def order(hit):
        return (-hit[score_key], -hit["aligned_pair_count"], hit["reference_start"],
                hit["strand"], hit["reference_end"], hit["query_start"], hit["query_end"],
                hit["cigar"])

    def overlaps(a, b, axis):
        a_start, a_end = a[f"{axis}_start"], a[f"{axis}_end"]
        b_start, b_end = b[f"{axis}_start"], b[f"{axis}_end"]
        shared = min(a_end, b_end) - max(a_start, b_start)
        return shared >= overlap * min(a_end - a_start, b_end - b_start)

    retained = []
    for hit in sorted((hit for hit in hits if hit[score_key] >= cutoff), key=order):
        if any(
            hit["strand"] == other["strand"]
            and overlaps(hit, other, "query") and overlaps(hit, other, "reference")
            for other in retained
        ):
            continue
        retained.append(hit)
        if len(retained) == limit:
            break
    return retained
