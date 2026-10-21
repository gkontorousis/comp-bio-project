# Probabilistic BLAST Implementation Plan

Deferred indexing/seeding ablations are kept in [`v2-indexing-seeding.md`](v2-indexing-seeding.md).

## Goal

Build a BLAST-like aligner for a short hard DNA query against the probabilistic chr22 ancestor in `data/`.

Main claim:

> Soft log-odds scoring against the probabilistic genome should recover the true locus better than a hard MAP baseline, especially in lower-confidence regions.

## Pipeline Overview

```mermaid
flowchart TB
  subgraph preprocess [A Preprocess once]
    load[Load fa and conf]
    PS[Build P and log-odds S]
    idx[Build MAP w-mer index]
    pkl[Persist pickle]
    load --> PS --> idx --> pkl
  end
  subgraph model [B Pair-HMM model]
    hmm[Define M I D states]
    emit[Match emissions from P_j]
    trans[Gap transitions]
    hmm --> emit
    hmm --> trans
  end
  subgraph search [C Query-time search]
    seed[Seed with T_seed]
    ung[Ungapped soft extend]
    gap[Banded Viterbi gapped extend]
    out[Ranked hits]
    seed --> ung --> gap --> out
  end
  pkl --> seed
  PS --> emit
  emit --> ung
  trans --> gap
  query[Hard query] --> seed
```

## Component A: Genome Preprocessing And Index Persistence

Run once per data version and word size `w`.

### Load Genome

Inputs:

- `data/chr22.maf.ancestors.42000000.complete.boreo.fa`
- `data/chr22.maf.ancestors.42000000.complete.boreo.conf`

Design:

| Decision | Choice |
|----------|--------|
| Sequence | Raw MAP string, length `L = 604466` |
| Confidence | One float per position; must match `L` |
| Alphabet | `A,C,G,T` |

### Build `P` And `S`

At position `j`, predicted base `b_j` with confidence `c_j` gives:

- `P_j(b_j) = c_j`
- each other base gets `(1 - c_j) / 3`

Column score:

```text
S(q, j) = log2(P_j(q) / f(q))
```

where `f(q)` is the empirical MAP base frequency, with uniform `0.25` as fallback.

Precompute:

- `P`: shape `(4, L)`
- `S`: shape `(4, L)`

### Build MAP w-mer Index

Index only MAP spellings from `.fa`, but store a confidence-like seed score for each hit.

```text
seed_score(j) = sum_{k=0..w-1} S(MAP[j+k], j+k)
```

Payload:

```text
w-mer -> [(pos, seed_score), ...]
```

Each hit list is sorted by `seed_score` descending. This lets us apply `T_seed` and optional `max_seeds` at query time without rebuilding.

Default `w = 11`.

### Persist

Use pickle:

```text
cache/indexes/w{w}_MAP.pkl
```

Keep metadata in `cache/indexes/meta.json`: `w`, data hash, build time. `cache/` should be gitignored.

## Component B: Pair-HMM Alignment Model

Use a pair-HMM framing for gapped alignment.

| State | Consumes Query? | Consumes Genome? | Meaning |
|-------|------------------|------------------|---------|
| `M` | yes | yes | Query base aligned to genome position |
| `I` | yes | no | Query insertion; gap in genome row |
| `D` | no | yes | Query deletion; gap in query row |

Only one `I` and one `D` state are needed.

### Emissions

The probabilistic genome only defines base emissions at reference positions. In the `M` state:

```text
emission score = S(q, j)
```

`I` and `D` do not use `P_j(q)` because there is no aligned query-base/genome-position pair.

### Transitions And Gaps

The `.conf` file does not define an indel process, so gap behavior is modeled separately with transition penalties.

| Transition | Meaning |
|------------|---------|
| `M -> I` or `M -> D` | Open a gap |
| `I -> I` or `D -> D` | Extend a gap |
| `I -> M` or `D -> M` | Close a gap |
| `M -> M` | Continue aligned bases |

Taking logs turns HMM path probabilities into additive scores. The `M/I/D` state structure creates affine-gap behavior:

```text
gap(length g) ~= gap_open + (g - 1) * gap_extend
```

Defaults:

- gap open: `5` bits
- gap extend: `0.5` bits

These are not derived from confidence; they are separate indel assumptions.

## Component C: Query-Time Probabilistic BLAST

Input: hard query `Q`, MAP index, `S`, `T_seed`, X-drop and gap parameters.

Output: ranked hits `(g_start, g_end, q_start, q_end, score)`.

### Seeding

For every query w-mer:

1. Look up sorted `(gpos, seed_score)` list.
2. Keep hits with `seed_score >= T_seed`.
3. Stop scanning once scores fall below `T_seed`.
4. Optionally cap with `max_seeds`.
5. Collapse nearby seeds on the same diagonal.

Defaults:

- `T_seed = 0`
- `max_seeds = inf`

### Ungapped Extension

Extend left and right along the seed diagonal. Add:

```text
S(Q[i], j)
```

Stop a direction when the running score falls more than `X_u` below the best seen score.

Default `X_u = 20` bits.

### Gapped Extension

Run banded Viterbi over `M/I/D` states around promising ungapped hits.

Traceback:

- `M`: consume query and genome
- `I`: consume query only
- `D`: consume genome only

Default gapped X-drop: `X_g = 40` bits.

No E-value in v1; report raw log-odds score and top-k hits.

## Component D: Hard Baseline

H0 shares the same seeds as the soft method. Only extension scoring changes:

| Decision | Choice |
|----------|--------|
| Seeds | Same pickle, same `T_seed`, same `max_seeds` |
| Match | `+2` against MAP letter |
| Mismatch | `-3` against MAP letter |
| Gaps/X-drop | Same as soft search |

This isolates the value of probabilistic scoring.

## Component E: Evaluation

### Query Generation

Layer 1: sample from the model.

1. Pick start `i`.
2. Pick length `ell in {50,100,200}`.
3. Sample `q_k ~ P_{i+k}`.

Layer 2: add query-side noise.

| Setting | `p_sub` | `p_indel` | Approx. at `ell=100` |
|---------|---------|-----------|-----------------------|
| Clean | 0 | 0 | 0 substitutions, 0 indels |
| Few | 0.05 | 0.01 | ~5 substitutions, ~1 indel |
| Stress | 0.10 | 0.02 | ~10 substitutions, ~2 indels |

Indel event: length-1 insertion or deletion, 50/50.

### Metrics

- Top-1 hit within +/- 5 bp of true start
- Recall@k
- Score margin vs best false hit
- Runtime
- Number of seeds and extensions
- Stratification by true-window mean confidence tercile

## Component F: Report

5-6 pages:

1. Introduction
2. Methods: preprocessing, pair-HMM, BLAST-style search, hard baseline
3. Results
4. Discussion: mismatch interpretation, indel assumptions, E-value future work
5. Bibliography

## Appendix: Smith-Waterman Equivalence

Smith-Waterman with affine gaps is the score-DP view of the same pair-HMM model:

- logs turn HMM path probabilities into sums
- `M` emissions become soft log-odds scores `S(q, j)`
- `I`/`D` transitions become affine gap penalties
- local alignment corresponds to allowing start/end anywhere

Implementation can still use three DP matrices (`M`, `I`, `D`), but the paper should present the method as a pair-HMM/Viterbi model.

## Suggested Build Order

1. Preprocessing and pickle index
2. Pair-HMM Viterbi oracle on slices
3. Query-time search
4. Hard baseline
5. Experiments
6. Report

## Success Criteria

- Soft search recovers noiseless sampled queries at high top-1 accuracy.
- Soft beats hard under noise and/or low-confidence windows.
- Runtime is interactive for `ell <= 200` on the 604 kb database.
- Tests cover scoring, seed lookup, Viterbi traceback states, and a small end-to-end recovery case.
