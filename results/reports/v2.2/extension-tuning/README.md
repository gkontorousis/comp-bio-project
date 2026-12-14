# V2.2 extension tuning and held-out evaluation

Confirmation used 135 development positives and selected `(X_u,T_u,X_g)=(16,32,32)` bits. The final panel contained 45 positives per span and 225 total, plus 1,000 controls. The capped and uncapped searches shared the query panel, scoring, reporting cutoff, and other work limits.

- **Original Probalign settings** recovered 160/225 loci and reported hits on 5/1,000 controls.
- **Tuned Probalign** recovered 183/225 loci and reported hits on 3/1,000 controls.
- **Tuned Probalign without the gapped DP cap** recovered 217/225 loci and reported hits on 3/1,000 controls.
- **MAP-reference BLAST** recovered 223/225 loci and reported hits on 8/1,000 controls.

Disabling the gapped DP cap increased recovery by 15.1 percentage points (95% paired source-block bootstrap interval 10.4 to 20.2) and raised gapped work from 700 to 982 million cells.

[Summary](summary.json) · [Screen](screen-summary.json) · [Confirmation](confirmation-summary.json) · [Frozen settings](frozen-selection.json) · [Protocol](protocol.json) · [Held-out manifest](held-out/manifest.json) · [MAP signal](map-signal.json) · [Reproduce](../../../../README.md#full-v2-experiments)
