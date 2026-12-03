"""Run the local NCBI BLAST+ baseline on the MAP reference."""

from __future__ import annotations

import re
import shutil
import subprocess
import time
from pathlib import Path

from .dp import Alignment
from .hits import rank_hits, render_hit
from .io import Reference, read_fasta, reverse_complement, write_fasta

_FIELDS = ("qseqid qstart qend sstart send sstrand bitscore evalue btop")
_BTOP = re.compile(r"\d+|[ACGT-]{2}")
SCORE_KEY = "blast_bit_score"


def blast_executables(directory: Path | None):
    resolved = []
    for tool in ("blastn", "makeblastdb"):
        path = str((directory / tool).resolve()) if directory is not None else tool
        located = shutil.which(path)
        if located is None:
            if directory is not None:
                raise FileNotFoundError(f"BLAST+ executable not found: {path}")
            return None
        resolved.append(located)
    return tuple(resolved)


def _run(*args) -> str:
    completed = subprocess.run(list(map(str, args)), capture_output=True, text=True, check=False)
    if completed.returncode:
        raise RuntimeError(f"{Path(args[0]).name} failed: {completed.stderr.strip()}")
    return completed.stdout


def make_map_database(reference: Reference, output: Path, executables) -> dict:
    blastn, makeblastdb = executables
    output.mkdir(parents=True, exist_ok=True)
    fasta = output / "reference-map.fa"
    path = output / "reference-map"
    started = time.perf_counter()
    write_fasta(fasta, (("ancestral-reference", reference.map_sequence()),))
    _run(makeblastdb, "-in", fasta, "-out", path, "-dbtype", "nucl", "-blastdb_version", "4")
    return {
        "database": str(path), "preparation_seconds": time.perf_counter() - started,
        "version": _run(blastn, "-version").splitlines()[0], "task": "blastn",
        "evalue_ceiling": 10_000, "threads": 1,
    }


def btop_operations(btop: str) -> str:
    """Convert BLAST traceback to M/I/D in the displayed alignment order."""
    tokens = _BTOP.findall(btop)
    if "".join(tokens) != btop or not tokens:
        raise ValueError(f"invalid BLAST traceback {btop!r}")
    operations = []
    for pair in tokens:
        if pair.isdigit():
            operations.append("M" * int(pair))
        elif pair[0] == "-":
            operations.append("D")
        elif pair[1] == "-":
            operations.append("I")
        else:
            operations.append("M")
    return "".join(operations)


def search_map_database(
    reference: Reference, query_fasta: Path, output: Path, executables, database: dict,
    *, max_hits: int = 5, overlap: float = 0.8,
):
    queries = dict(read_fasta(query_fasta))
    blastn, _ = executables
    started = time.perf_counter()
    _run(
        blastn, "-task", database["task"], "-db", database["database"], "-query", query_fasta,
        "-strand", "both", "-evalue", database["evalue_ceiling"],
        "-num_threads", database["threads"], "-outfmt", f"6 {_FIELDS}", "-out", output,
    )
    seconds = time.perf_counter() - started
    by_query = {identifier: [] for identifier in queries}
    with output.open(encoding="utf-8") as handle:
        for line in handle:
            identifier, q1, q2, s1, s2, sstrand, bits, evalue, btop = line.split()
            q1, q2, s1, s2 = map(int, (q1, q2, s1, s2))
            query_forward = q1 <= q2
            reference_forward = sstrand == "plus"
            strand = "+" if query_forward == reference_forward else "-"
            query = queries[identifier]
            start, end = min(q1, q2) - 1, max(q1, q2)
            ops = btop_operations(btop)
            if strand == "-":
                query = reverse_complement(query)
                start, end = len(query) - end, len(query) - start
            alignment = Alignment(
                start, end, min(s1, s2) - 1, max(s1, s2), float(bits),
                ops if reference_forward else ops[::-1],
            )
            hit = render_hit(alignment, query, reference.called, strand, score_key=SCORE_KEY)
            hit["blast_evalue"] = float(evalue)
            by_query[identifier].append(hit)
    return [
        {"query_id": identifier, "query_length": len(query), "status": "complete",
         "stop_reason": None, "hits": rank_hits(by_query[identifier], 0.0, max_hits, overlap,
                                               score_key=SCORE_KEY)}
        for identifier, query in queries.items()
    ], seconds
