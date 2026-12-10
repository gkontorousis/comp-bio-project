# Probalign V2 benchmark

Both Probalign rankers used the same weighted-seed candidates and representative tracebacks. A reported hit recovered its source locus when it covered at least 75% of the simulated reference interval. Pair precision and recall measure the aligned base pairs of the top reported hit.

## Held-out results at the primary cutoff

Recovery counts use all positive queries, including incomplete searches. False-hit counts use completed IID controls.

| Method | Top-1 | Top-5 | Completed positives | Controls with a hit |
| --- | ---: | ---: | ---: | ---: |
| Weighted seeds + Forward | 559/792 | 559/792 | 788/792 | 11/1000 (1.10%) |
| Weighted seeds + Viterbi | 559/792 | 559/792 | 788/792 | 11/1000 (1.10%) |
| Called seeds + Forward | 563/792 | 563/792 | 792/792 | 10/1000 (1.00%) |
| MAP-reference BLAST | 779/792 | 780/792 | 792/792 | 6/1000 (0.60%) |

## Top-1 recovery by source span

| Bases | Weighted + Forward | Weighted + Viterbi | Called + Forward | MAP BLAST |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 158/180 | 158/180 | 158/180 | 167/180 |
| 500 | 141/180 | 141/180 | 141/180 | 180/180 |
| 1000 | 128/180 | 128/180 | 128/180 | 180/180 |
| 5000 | 97/180 | 97/180 | 98/180 | 180/180 |
| 10000 | 35/72 | 35/72 | 38/72 | 72/72 |

## Paired top-1 differences

Differences are in percentage points. Intervals use the same source blocks for both methods.

- Weighted seeds + Forward minus Weighted seeds + Viterbi was +0.00 points (95% paired source-block interval +0.00 to +0.00).
- Weighted seeds + Forward minus Called seeds + Forward was -0.51 points (95% paired source-block interval -0.93 to -0.12).
- Weighted seeds + Forward minus MAP-reference BLAST was -27.78 points (95% paired source-block interval -30.31 to -24.87).

Before score cutoffs, Forward moved a true locus into first place on 0 queries and out of first place on 0 queries.

All four top-1 disagreements between weighted and called seeds were searches where weighted seeding reached a work cap and called seeding completed and recovered the locus. Across the 84 stress queries at 5,000 and 10,000 bases, both Probalign seeding policies completed and found a true seed and a true anchor for every query. Neither policy reported a hit covering 75% of the source interval. BLAST recovered all 84 at rank 1.

The 10,000-base held-out panel used eight loci per confidence group, with one query per edit condition at each locus. Shorter spans used twenty loci per confidence group. The timing records cover the Python pipeline with compiled DP kernels and five concurrent Probalign workers. BLAST ran as a separate single-threaded batch.

## Signal retained by the MAP reference

Even low-confidence stress queries offered a median of 542 and 1,042.5 exact true-locus 11-mers at 5,000 and 10,000 bases, respectively, before masking. The same cohorts had median MAP identity of 82.7% and 82.6% at true aligned pairs. The reciprocal interval-overlap check reproduced every top-1 and top-5 count in both panels. [Per-query signal and overlap audit](map-signal.json)

## Artifacts

- [Full summary](summary.json) includes the confidence and edit-condition breakdowns, search work, completion, and nearby operating points.
- [Frozen design](frozen-design.json) and [score cutoffs](frozen-hit-cutoffs.json) record the choices made on development data.
- [Long-span pilot](feasibility/summary.json) and [cap trials](feasibility/cap_trials.json) record why the search caps and long-span sample sizes changed.
- [Query manifest](queries/manifest.json) records the sampling rules and confidence distributions. Each split has FASTA and truth JSONL files under `queries/`.
- [Seed availability by group](sampled-locus-seed-summary.csv) and [rank changes](forward-precutoff-rank-changes.jsonl) are available alongside the per-query hit and metric records.
- [Run provenance](run-provenance.json) records source hashes, compiler and command.
