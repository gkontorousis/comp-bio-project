# Probabilistic Genome Local Alignment

**Local alignment, the pair-HMM framework, weighted seeding, and log-space computation are agreed directions. Numerical defaults and the precise local scoring construction remain proposals to validate.**

## 1. Project objective

Develop a BLAST-inspired algorithm that finds local alignments between an explicit DNA query and a probabilistic reference genome.

The reference provides a probability distribution over nucleotides at each position. The algorithm should use that uncertainty when discovering candidate regions and scoring alignments.

Like BLAST, it may align only part of the query. Both query ends and reference flanks may remain unaligned.

The main research questions are:

1. Does retaining reference uncertainty improve alignment and locus recovery?
2. Does weighted seeding discover useful regions that conventional seeds miss?
3. What sensitivity is lost through search heuristics, and what computational speed is gained?

Improvement over a baseline is a hypothesis, not a requirement for project success. The handout emphasizes the quality of the approach, evaluation, and interpretation.

## 2. Overall architecture

```text
OFFLINE
Called reference + confidence values
                ↓
Nucleotide probability matrix
                ↓
Conventional and weighted w-mer indexes

QUERY TIME
Query and reverse complement
                ↓
Seed lookup
                ↓
Cluster hits into candidate reference regions
                ↓
Local pair-HMM alignment using Viterbi
                ↓
Traceback, deduplication, and ranking
                ↓
Coordinates, score, coverage, gaps, and alignment
```

Forward scoring will be added after Viterbi is correct. Initially, it will sum alternative paths within fixed alignment intervals.

## 3. Scope and implementation order

The first working version includes:

- Validated reference and query input.
- Reference probability distributions and substitution emissions.
- Exact local Viterbi alignment on small reference windows.
- Traceback and interpretable alignment output.
- Conventional and weighted seed indexes.
- Deterministic candidate clustering.
- Synthetic query generation and controlled comparisons.

Subsequent milestones:

1. Fixed-interval Forward scoring.
2. Profiling and larger experiments.
3. Validated acceleration through banding, screening, or pruning.

Initially exclude:

- BLAST E-values and normalized bit scores.
- Calibrated mapping confidence.
- Forward–Backward posterior decoding.
- Learning transition probabilities from data.
- Context-dependent indel probabilities.
- Exact dynamic programming against the entire genome for every query.

## 4. Input and coordinate conventions

### Reference

Accept the dataset’s raw sequence format and, separately, single-record FASTA.

The current reference contains 604,466 positions. The general loader should support other lengths.

### Confidence values

Require exactly one finite value in `[0,1]` per reference position.

### Queries

Accept multiple FASTA records with unique identifiers and nonempty sequences.

Initially support only `A`, `C`, `G`, and `T`. Reject ambiguous symbols explicitly rather than silently converting them.

### Coordinates and arithmetic

- Use zero-based, half-open intervals: `[start, end)`.
- Reference coordinates refer to the supplied fragment.
- Do not infer chromosome offsets from the filename.
- Use `float64` for the initial exact implementation.
- Use the alphabet order `A, C, G, T`.

Call the supplied letters the **called reference**, rather than automatically calling them the MAP reference. Under the confidence model, a called base with confidence below `0.25` is not the most probable nucleotide.

## 5. Reference probability model

For called base \(r_j\) and confidence \(c_j\):

\[
P_j(b)=
\begin{cases}
c_j & b=r_j,\\
(1-c_j)/3 & b\neq r_j.
\end{cases}
\]

This interpretation comes directly from the dataset description.

Store the matrix as shape `(L, 4)`. Each row must sum to one.

The model assumes independence between reference positions. It does not represent linked alternatives or haplotypes.

## 6. Background and substitution models

### Background distribution

Our proposed default is the expected overall reference composition:

\[
f(b)=\frac{1}{L}\sum_{j=1}^{L}P_j(b).
\]

Also support uniform background frequencies:

\[
f(A)=f(C)=f(G)=f(T)=0.25.
\]

Compare these choices experimentally. Hold the background fixed when comparing hard and probabilistic reference models.

Require positive background probabilities. Do not silently smooth a degenerate background.

### Separate substitution process

Reference uncertainty and query substitutions are different mechanisms.

Define:

\[
E(q\mid b)=
\begin{cases}
1-\epsilon & q=b,\\
\epsilon/3 & q\neq b.
\end{cases}
\]

The match-state emission becomes:

\[
e_M(q_i,j)=\sum_b P_j(b)E(q_i\mid b).
\]

This marginalizes over the unknown reference nucleotide.

When \(\epsilon=0\):

\[
e_M(q_i,j)=P_j(q_i).
\]

Proposed initial search setting: \(\epsilon=0.02\). This is an experimental starting value, not a literature-calibrated biological estimate.

For insertions:

\[
e_I(q)=f(q).
\]

Deletions emit no query nucleotide.

## 7. Pair-HMM states and transitions

| State | Interpretation | Consumes |
|---|---|---|
| \(M\) | Aligned pair, including possible substitution | Query and reference |
| \(I\) | Insertion in query | Query only |
| \(D\) | Deletion from query | Reference only |

Use position-independent transitions initially. Reference confidence affects emissions, not gap probabilities.

Our proposed core model starts in \(M\) and ends through \(M\rightarrow End\). Therefore, the first and last columns of a reported core are aligned pairs.

Do not initially allow direct \(I\rightarrow D\) or \(D\rightarrow I\) transitions.

| From | \(M\) | \(I\) | \(D\) | End |
|---|---:|---:|---:|---:|
| \(M\) | \(1-\alpha_I-\alpha_D-\omega\) | \(\alpha_I\) | \(\alpha_D\) | \(\omega\) |
| \(I\) | \(1-\beta_I\) | \(\beta_I\) | 0 | 0 |
| \(D\) | \(1-\beta_D\) | 0 | \(\beta_D\) | 0 |

Proposed starting parameters:

```text
alpha_I = alpha_D = 0.005
beta_I  = beta_D  = 0.30
omega   = 0.01
```

These produce normalized transition rows.

Gap length, conditional on entering a gap, is geometric:

\[
P(L=k)=(1-\beta)\beta^{k-1},
\qquad
E[L]=\frac{1}{1-\beta}.
\]

These parameters need sensitivity analysis.

## 8. Proposed local scoring model

**This is our explicit modeling proposal, not yet a frozen or literature-verified construction.**

We need to specify more than base scores: termination and length assumptions also affect which local alignments are preferred.

### Alternative model

\(H_1\) generates a nonempty aligned core using the pair-HMM, conditional on a chosen reference start.

If generation attempts to consume beyond the finite reference, it produces an explicit failure outcome. Do not silently renormalize transitions at the boundary.

### Background model

\(H_0\) generates an unrelated, nonempty DNA segment:

1. Generate length \(n\) from a geometric distribution.
2. Generate each nucleotide independently from \(f\).

\[
P_{H_0}(q)=
\eta(1-\eta)^{n-1}
\prod_{i=1}^{n} f(q_i).
\]

Proposed initial setting: \(\eta=0.01\).

### Score

For query segment \(q\), alignment path \(A\), and reference start \(j_0\):

\[
S(q,A,j_0)=
\log_2
\frac{
P_{H_1}(q,A,End\mid P,j_0)
}{
P_{H_0}(q)
}.
\]

Search for the highest-scoring local intervals and paths.

This is a **local segment log-likelihood ratio**. It is not:

- The probability of the full query given the genome.
- A posterior probability that a locus is correct.
- A BLAST E-value.
- An automatic correction for searching many positions.

Query flanks lie outside this segment objective.

## 9. Exact local Viterbi recurrence

Let:

\[
r_0=1-\eta,
\]

\[
u_M(i,j)=
\log_2\frac{e_M(q_i,j)}{f(q_i)}
-\log_2 r_0,
\]

\[
u_I(i)=
\log_2\frac{e_I(q_i)}{f(q_i)}
-\log_2 r_0
=-\log_2 r_0,
\]

and:

\[
K=\log_2\omega+\log_2r_0-\log_2\eta.
\]

The length correction applies to both \(M\) and \(I\), because both consume query bases.

For consumed-prefix indices \(i,j\):

\[
M_{i,j}=u_M(i-1,j-1)+
\max
\begin{cases}
0,\\
M_{i-1,j-1}+\log_2a_{MM},\\
I_{i-1,j-1}+\log_2a_{IM},\\
D_{i-1,j-1}+\log_2a_{DM}.
\end{cases}
\]

\[
I_{i,j}=u_I(i-1)+
\max
\begin{cases}
M_{i-1,j}+\log_2a_{MI},\\
I_{i-1,j}+\log_2a_{II}.
\end{cases}
\]

\[
D_{i,j}=
\max
\begin{cases}
M_{i,j-1}+\log_2a_{MD},\\
D_{i,j-1}+\log_2a_{DD}.
\end{cases}
\]

Initialize borders to \(-\infty\).

The explicit zero branch in \(M\) starts a new core. Do not reset \(I\) or \(D\) to zero.

A completed alignment ends in \(M\), with score:

\[
M_{i,j}+K.
\]

Recover traceback and independently recompute its score.

An earlier numerical check found agreement between this recurrence and direct exhaustive probability calculations on 30 tiny random examples. That checks the arithmetic, not the biological suitability or performance of the model.

## 10. Numerical stability and Forward scoring

Perform calculations in log space.

- Products become sums.
- Probability zero becomes \(-\infty\).
- Viterbi uses maxima.
- Forward uses log-sum-exp.
- Handle an all-impossible log-sum-exp explicitly.

Do not replace impossible probabilities with undocumented small values.

### Initial Forward implementation

Compute Forward only on fixed query and reference intervals:

- Start at their first aligned pair.
- End at their last aligned pair.
- Sum all valid internal paths.
- Use the same emissions, transitions, and null model.

Its score must be at least the corresponding fixed-interval Viterbi score.

Name the output `forward_segment_log_odds_bits`.

Do not sum overlapping candidate windows and interpret the result as a calibrated locus probability. Reranking Viterbi-selected intervals with Forward is a separate experiment with selection effects.

## 11. Weighted indexing

For a word \(s\) of length \(w\) at reference start \(j\):

\[
P(s\mid j)=
\prod_{k=0}^{w-1}P_{j+k}(s_k).
\]

Retain the occurrence when:

\[
P(s\mid j)\geq\tau.
\]

Compute this in log space.

The initial index uses \(P\), not substitution-adjusted emissions. It represents plausible reference words. Exact query matches to those words remain a heuristic when substitutions and indels occur.

### Construction

- Encode words using two bits per nucleotide.
- Enumerate qualifying words using depth-first search.
- Prune using the prefix probability and maximum possible remaining probability.
- Retain threshold equality.
- Skip zero-probability branches.
- Store positions and log probabilities.

Verify construction against exhaustive enumeration on tiny inputs.

### Conventional comparator

Index exactly one called-reference word per window, without probability filtering.

### Proposed pilot grid

```text
w   ∈ {7, 9, 11}
tau ∈ {0.01, 0.05, 0.10}
```

Profile 10,000 regularly spaced reference windows before building large indexes.

Proposed initial build guards:

- Five million occurrences.
- One GiB observed memory increase.

Exceeding a budget must produce an explicit incomplete-build error, not a silently truncated index.

### Persistence

Use metadata JSON and packed NumPy arrays under ignored `cache/`.

Record input hashes, schema version, alphabet, dimensions, index mode, parameters, dtypes, occurrence counts, and build time.

Validate metadata before cache reuse.

## 12. Candidate generation

For both query orientations:

1. Generate overlapping query words.
2. Retrieve matching index occurrences.
3. Record query position, reference position, and diagonal:
   \[
   d=gpos-qpos.
   \]
4. Cluster approximately consistent seed hits.
5. Form reference windows.
6. Run local alignment within those windows.

Proposed initial clustering:

- Connect hits whose query starts differ by at most 50 bases.
- Require diagonal difference at most 10.
- Use connected components.

For a component:

```text
candidate_start = min(diagonal) - 32
candidate_end   = max(diagonal) + query_length + 32
```

Clip to reference bounds and merge overlapping windows on the same strand.

These margins are heuristics, not guarantees.

Initially use unbanded alignment. Seeds select regions but do not force the final path through a seed.

Record seed counts, candidate widths, clipping, and evaluated DP cells. Treat resource limits separately from biological no-hit results.

## 13. Hit reporting

Retain up to five nonredundant hits initially.

Deduplicate lower-ranked same-strand hits when both their query and reference intervals substantially overlap a retained hit. Proposed overlap threshold: `0.8`, using overlap divided by shorter interval length.

Required fields:

- Query ID and length.
- Strand.
- Query and reference start/end coordinates.
- Viterbi log-odds score.
- Optional Forward segment score.
- Query coverage.
- Alignment length.
- Inserted/deleted bases and gap openings.
- Identity against called reference letters.
- CIGAR and optionally aligned strings.
- Configuration and completion status.

Query coverage is:

\[
\frac{q_{end}-q_{start}}{\text{query length}}.
\]

For reverse-oriented interval \([a,b)\), original-query coordinates are:

\[
[m-b,m-a).
\]

CIGAR traverses the forward reference and oriented query.

Use JSONL as canonical output and TSV as a derived view.

An initial zero-bit reporting threshold is for development only. Choose the final threshold using negative development controls, then freeze it before testing.

## 14. Simulation and ground truth

Store explicit RNG seeds, source regions, latent bases, strand, operation paths, and query-to-reference mappings.

Use two generators:

### HMM-matched generation

Sample the HMM directly, including termination and boundary failures.

Optionally add unrelated query flanks to test locality.

If accepting only selected query lengths, document that conditioning and the acceptance rate.

### Fixed-span stress generation

Start from reference spans of 50, 100, or 200 positions.

1. Sample latent reference nucleotides.
2. Introduce explicitly specified substitutions and indels.
3. Record actual changes and the true mapping.

Initial noise settings:

| Setting | Substitution rate | Indel-event rate |
|---|---:|---:|
| No added noise | 0 | 0 |
| Moderate | 0.05 | 0.01 |
| Stress | 0.10 | 0.02 |

Also test error processes different from the search HMM, including non-geometric gap lengths.

“No added noise” still permits differences from called reference letters through probabilistic reference sampling.

Split source regions into development and test blocks before sampling. Prevent source overlap across those splits.

## 15. Baselines and evaluation

| Comparison | Effect isolated |
|---|---|
| Hard versus probabilistic reference on identical candidate windows | Reference uncertainty |
| Conventional versus weighted seeds with the same HMM | Candidate discovery |
| Fixed-interval Viterbi versus Forward | Best path versus summed paths |
| Exact versus accelerated DP | Heuristic losses |
| Complete search variants | Practical overall performance |

Measure:

- Seed recall.
- Candidate-region recall.
- Top-1 and top-5 locus recovery.
- Query coverage.
- Alignment-pair precision and recall.
- False-hit rates on unrelated queries.
- Index size and construction time.
- Peak memory and query latency.
- Seed counts, candidate counts, widths, and DP cells.

Because this is local alignment, start-coordinate error alone is insufficient. Report whether a method recovers only a tiny correct fragment or most of the source-derived query.

No-hit queries count as recovery failures. Resource errors remain explicit and contribute to practical completion rates.

Use paired comparisons on identical query manifests and report uncertainty, accounting for dependence among overlapping source regions.

## 16. Proposed code structure

```text
src/probalign/
    io.py
    model.py
    dp.py
    index.py
    candidates.py
    search.py
    simulate.py
    evaluate.py
    cli.py

tests/
configs/
cache/
results/
```

Start with Python, NumPy, and pytest. Profile before introducing compiled or JIT dependencies.

Proposed commands:

```bash
python -m probalign index --config configs/pilot.json

python -m probalign search \
  --config configs/pilot.json \
  --queries queries.fa \
  --output hits.jsonl

python -m probalign simulate \
  --config configs/simulation.json \
  --output benchmark/

python -m probalign evaluate \
  --truth benchmark/truth.jsonl \
  --hits hits.jsonl
```

These interfaces are planned, not implemented.

## 17. Verification milestones

Before large experiments:

1. Validate input and probability normalization.
2. Compare tiny fixed-interval paths against direct probability enumeration.
3. Compare local DP against exhaustive interval enumeration.
4. Reconstruct scores from traceback.
5. Check reverse-strand coordinates.
6. Validate weighted indexes against exhaustive words.
7. Exercise deliberate seed failures and repeated loci.
8. Check long-query numerical stability.
9. Verify fixed-interval Forward is at least Viterbi.
10. Profile pilot resource usage before scaling.

## 18. Research foundations

| Reference | Role |
|---|---|
| **Durbin et al. (1998), *Biological Sequence Analysis*.** [DOI](https://doi.org/10.1017/CBO9780511790492) | Pair-HMM, Viterbi, Forward, and null-model foundations |
| **Altschul et al. (1997), “Gapped BLAST and PSI-BLAST.”** [DOI](https://doi.org/10.1093/nar/25.17.3389) | Local seed-and-extend architecture |
| **Frith (2020), “How sequence alignment scores correspond to probability models.”** [DOI](https://doi.org/10.1093/bioinformatics/btz576) | Consistent relationship between scores, gaps, and probability models |
| **Frith, Wan & Horton (2010), “Incorporating sequence quality data into alignment improves DNA read mapping.”** [DOI](https://doi.org/10.1093/nar/gkq010) | Uncertainty-aware alignment precedent |
| **“Indexing Weighted Sequences: Neat and Efficient.”** [DOI](https://doi.org/10.1016/j.ic.2019.104462) | Weighted-index methods to investigate |
| **Hamada et al. (2011), “Probabilistic alignments with quality scores…”** [Journal link](https://academic.oup.com/bioinformatics/article/27/22/3085) | Alternative alignments and probabilistic decoding |

Full-text review remains outstanding for important details. In particular:

- Review Frith’s probability-model paper before freezing our local scoring construction.
- Verify the weighted-index paper’s complete metadata and assumptions.
- Check quality-aware emission formulas before claiming equivalence.

The literature supports the broad components. It does not automatically validate our parameters, our combined algorithm, or a novelty claim.

## 19. Remaining decisions

The most important unresolved item is the **precise local scoring construction in sections 8–9**. It is explicit and has a small arithmetic sanity check, but still needs mathematical and literature review.

Other proposed choices requiring pilot evidence:

- Substitution and transition parameters.
- Background and null length distributions.
- Seed length and probability threshold.
- Candidate clustering and margins.
- Reporting threshold.
- Resource budgets.

The intended contribution is the implementation and controlled evaluation of **weighted candidate discovery combined with probabilistic local alignment for this ancestral genome**.
