# V2 component comparisons at the selected settings

Both comparisons use \((X_u,T_u,X_g)=(16,32,32)\) bits, the frozen span-specific work caps, and the same profile HMM. The seeding comparison changes the index from weighted 11-mers to called-reference 11-mers. The ranking comparison uses the same weighted-seed candidate groups and representative tracebacks, ranked by Forward or the anchored Viterbi score.

Calibration uses the archived confirmation panel of 117 positives and 500 controls. Evaluation uses the archived final held-out panel of 189 positives and 1,000 independent controls. The run reproduced the saved weighted Forward hits and completion statuses on both panels. The MAP-reference BLAST rows reuse the saved searches on those same queries. Each search configuration has separate reporting cutoffs calibrated on development controls at targets of 0.5%, 1%, and 2%.

| Configuration | Top-1 and top-5 | Completed positives | Controls with at least one hit |
| --- | ---: | ---: | ---: |
| Probalign (weighted seeds + Forward) | 165/189 | 169/189 | 14/1,000 |
| Called seeds + Forward | 169/189 | 174/189 | 15/1,000 |
| Weighted seeds + anchored Viterbi | 165/189 | 169/189 | 14/1,000 |
| MAP-reference BLAST | 187/189 | 189/189 | 2/1,000 |

Weighted seeds found a true seed and anchor on 189 queries, compared with 188 for called seeds. The extra query was a 100-base low-confidence stress query recovered by weighted seeding. Called seeds recovered five queries that the weighted search left incomplete, four at 5,000 bases and one at 10,000. The paired difference for weighted minus called seeds was −2.1 percentage points, with a 95% source-block bootstrap interval from −4.5 to 0.5 points. Positive queries averaged about 4,077 seed hits with weighted seeding and 1,841 with called seeds.

Forward moved zero true loci into or out of first place before the reporting cutoffs. Both rankers recovered the same queries after calibration. Positive queries used an average of 17.7 million Forward cells. The Viterbi per-query timings in the saved metrics subtract the measured Forward computation from the shared search time. Recovery counts for all methods stayed the same at the two nearby development targets.

- [Summary](summary.json) includes operating points, paired uncertainty intervals, and the full span, confidence, and edit breakdown.
- [Design and input checksums](design.json) and [frozen cutoffs](frozen-hit-cutoffs.json) record the search settings and thresholds.
- [Seed availability by stratum](sampled-locus-seed-summary.json) and [per sampled locus](sampled-locus-seed-availability.jsonl) quantify starts with no indexed word and starts with at least one alternate spelling.
- [Pre-cutoff Forward rank changes](forward-precutoff-rank-changes.jsonl) is empty because there were zero changes in top-ranked locus recovery.

To reproduce from the repository root using the compiled kernels, choose a new output directory.

```sh
PROBALIGN_KERNELS="$PWD/cache/native/kernels-v2.dylib" PYTHONPATH=src \
  python scripts/compare_v2_components.py --output results/v2/runs/final-components-repeat --workers 6
```
