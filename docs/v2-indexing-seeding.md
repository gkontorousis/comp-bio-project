# v2 notes — Indexing / seeding variants (deferred)

Parked material from the main implementation plan. Not in scope for v1; keep for later ablations or report stretch content.

Related: the v1 MAP pickle already stores `(pos, seed_score)` sorted descending, so most of these are **search-time hyperparameter** changes on the same file. Only S4 needs a new pickle.

## Claim

Seeding/indexing choices trade **sensitivity** (finding the true locus) against **compute** (seeds per query, extensions run). Soft or confidence-ranked seeds should help most where MAP is unreliable.

Indexing and seeding are the same design surface — the index is the seed dictionary; seeding queries it at search time.

## Variant catalog

All of H0 / S0 / S0-all / S2 share `w*_MAP.pkl` (sorted `(pos, seed_score)`). Differences are extension scoring and `(T_seed, max_seeds)` only — except S4.

| ID | Name | Pickle | Search hyperparameters | Extension |
|----|------|--------|--------------------------|-----------|
| **H0** | Hard baseline | `w*_MAP.pkl` | same as S0 for fair compare | hard +2/−3 |
| **S0** | Soft + filtered MAP (v1 default) | `w*_MAP.pkl` | `T_seed = 0`, `max_seeds = inf` | soft |
| **S0-all** | Soft + unfiltered MAP | same | `T_seed = -inf`, `max_seeds = inf` | soft |
| **S2** | Soft + ranked cap | same | `T_seed` (optional) + finite `max_seeds` | soft |
| **S3** | Query-vs-P soft seed gate | same | as S0, plus query-word log-odds ≥ `T` at hit | soft |
| **S4** | Alternate spellings | `w*_S4.pkl` | own `T_seed` / `max_seeds` on that index | soft |

**Seed score (canonical):**  
`seed_score(j) = sum_k log2(P_{j+k}(MAP_base) / f(MAP_base))` — stored with each hit; same units as alignment log-odds.

Hyperparameter effects on the sorted list:

| Setting | Meaning |
|---------|---------|
| `T_seed = -inf`, `max_seeds = inf` | unfiltered MAP (S0-all) |
| `T_seed = 0`, `max_seeds = inf` | confidence-filtered (S0 / v1) |
| `T_seed = -inf`, `max_seeds = 200` | ranked cap only (S2-ish) |
| `T_seed = 2`, `max_seeds = 200` | both |

**Suggested ablation order:** S0 → S0-all → S2 (`max_seeds` sweep) → `T_seed` sweep → S4. No MAP pickle rebuild when sweeping hyperparameters.

## Expected compute vs accuracy

| Variant | Storage | Seeds per query | Extensions | Expected accuracy effect |
|---------|---------|-----------------|------------|--------------------------|
| **H0** | One MAP pickle O(L) | After filter/cap | Same policy as S0 | Weak scoring in uncertain regions |
| **S0** | Same pickle | `T_seed` cuts low scores | Fewer → faster | May miss loci with only weak MAP seeds |
| **S0-all** | Same pickle | All hits used | More → slower | Higher seed recall; more false seeds |
| **S2** | Same pickle | Prefix of sorted lists | Bounded → faster | Risk missing if true hit ranks below `max_seeds` |
| **S4** | Larger separate pickle | More spellings | Slower | Better when query ≠ MAP spelling |

Complexity notes:

- **Build/storage (MAP):** O(L) entries with floats; sort each bucket descending once at build.
- **Lookup:** O(ell) w-mers; take sorted prefix until `seed_score < T_seed`, then apply `max_seeds`.
- **Extension** still dominates once seeds are accepted.

S0 vs H0: identical seeds; score quality differs. S0 vs S0-all vs S2: same pickle, hyperparameters only.

## Comparative evaluation (if/when pursued)

**Fixed benchmark suite** (generate once, reuse):

1. Draw `N` queries (e.g. `N ≥ 200` per cell) with known true start `i`.
2. Factors (same as v1 query generator / noise grid):
   - Query length `ell ∈ {50, 100, 200}`
   - Noise: `(p_sub, p_indel) ∈ {(0,0), (0.05,0.01), (0.10,0.02)}`
   - True-window mean confidence tercile: low / mid / high
3. Run each setting on identical queries; sweep `(T_seed, max_seeds)` on the shared MAP pickle.

**Accuracy metrics:** top-1 locus accuracy (±5 bp); recall@k; miss breakdown (no seed vs wrong rank); score margin.

**Compute metrics:** index build time/entries/memory; per-query wall time, seed hits, ungapped/gapped extensions; optional time to first correct hit for S2.

**How to decide winners:** primary = accuracy in low-confidence + noisy cells; secondary = runtime and extensions/query; report a small Pareto summary.

**Deliverables:** `results/ablation_*.csv`, variant × confidence-tercile table, runtime bar plot.

## Parameter sweeps

| Parameter | Sweep |
|-----------|-------|
| `T_seed` | `{-inf, 0, 2, 5}` bits (search-time; same pickle) |
| `max_seeds` | `{inf, 50, 200, 1000}` (search-time; same pickle) |
| `pi` (S4 only) | `{0.05, 0.01}` or top-2 spellings per position |
