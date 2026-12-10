# V2 extension tuning

The development sweep selected $(X_u,T_u,X_g)=(16,32,32)$ bits. The original settings were $(12,16,16)$ bits. Both used weighted 11-mers, the same profile HMM, fixed-endpoint Forward ranking, and the original span-specific work caps.

## Development selection

The screening panel comprised 90 positives spanning all five source lengths, confidence groups, and edit conditions. The initial gapped drop comparison at the original trigger showed why coverage and completion must be examined together.

| Gapped drop | Completed | Qualifying candidate among completed searches | Qualifying candidate including provisional |
| ---: | ---: | ---: | ---: |
| 16 bits | 90/90 | 61/90 | 61/90 |
| 24 bits | 72/90 | 64/90 | 79/90 |
| 32 bits | 44/90 | 44/90 | 89/90 |

The revised trigger reduced the number of anchors reaching gapped extension. Forward confirmation on 117 development positives gave 83, 101, and 103 top-1 recoveries for $(12,16,16)$, $(12,32,32)$, and $(16,32,32)$ bits, respectively. Each setting reported hits on five of the 500 completed controls at its calibrated cutoff. [Screen](screen-summary.json) · [Confirmation](confirmation-summary.json) · [Frozen selection and cutoffs](frozen-selection.json)

## Fresh held-out comparison

| Configuration | Top-1 locus recovery | Completed positives | Controls with a hit |
| --- | ---: | ---: | ---: |
| Original Probalign | 138/189 (73.0%) | 186/189 | 18/1,000 |
| Tuned Probalign | 165/189 (87.3%) | 169/189 | 14/1,000 |
| MAP-reference BLAST | 187/189 (98.9%) | 189/189 | 2/1,000 |

The tuned search gained 14.3 percentage points over the original settings (95% paired source-block bootstrap interval 10.7 to 18.8 points). It trailed BLAST by 11.6 points (95% interval 6.7 to 16.2 points). The paired results group queries by source block. The fresh queries reuse the original held-out blocks with a new sampling seed and exclude the original starts at the same span. Source intervals can still overlap.

The tuned search recovered 5/9 stress loci at 5,000 bases, while the original recovered 0/9. At 10,000 bases the tuned search proposed a qualifying interval for 16/18 queries in the moderate and stress conditions. All 16 stopped at the gapped work cap, leaving a provisional interval. The remaining two completed without a qualifying interval. The tuned search recovered 9/9 of the no-added-edits loci at 10,000 bases.

[Full summary with span, confidence and edit breakdowns](summary.json) · [Fresh query manifest](held-out/manifest.json) · [Per-query results and diagnostics](evaluation/) · [Protocol](protocol.json)

Run from the repository root with the compiled V2 kernels and local BLAST+.

```sh
PROBALIGN_KERNELS="$PWD/cache/native/kernels-v2.dylib" PYTHONPATH=src \
  python scripts/tune_v2.py --output results/v2/runs/extension-tuning-repeat \
  --blast-bin /path/to/blast/bin --workers 6
```
