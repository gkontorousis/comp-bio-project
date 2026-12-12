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
Ungapped extension from seed hits with X-drop
                ↓
Seed-anchored gapped Viterbi with X-drop
                ↓
Traceback, deduplication, and ranking
                ↓
Coordinates, score, coverage, gaps, and alignment
```

Optional Forward scoring sums alternative paths within fixed alignment intervals after Viterbi returns a hit.

## 3. Scope and implementation order

The first working version includes:

- Validated reference and query input.
- Reference probability distributions and substitution emissions.
- Exact local Viterbi on small reference intervals for verification.
- Traceback and interpretable alignment output.
- Conventional and weighted seed indexes.
- Ungapped seed extension and seed-anchored gapped Viterbi with X-drop.
- Synthetic query generation and controlled comparisons.

Subsequent milestones:

1. Evaluate fixed-interval Forward scores for reranking.
2. Profiling and larger experiments.
3. Evaluate whether a two-hit trigger or banding reduces extension work at comparable locus recovery.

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

### Substitutions within the match state

Reference uncertainty and query substitutions are different mechanisms, both represented in the pair-HMM. The reference distribution \(P_j(b)\) gives the probability that the unknown true base at position \(j\) is \(b\). The match-state emission model \(E(q\mid b)\) gives the probability of observing query base \(q\) given that true base. A substitution is a match-state emission with \(q\neq b\); insertion and deletion states model gaps instead. State transitions choose the alignment path, including when to open or extend a gap. They do not themselves specify which nucleotide is emitted.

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

The sum considers each possible true base \(b\). For each one, multiply the chance that it is the true base by the chance that it produces \(q_i\), then add the four possibilities. Equivalently:

\[
e_M(q_i,j)=P_j(q_i)(1-\epsilon)+[1-P_j(q_i)]\epsilon/3.
\]

This is the law of total probability applied to a match emission conditional on the supplied reference profile. Frith, Wan and Horton sum over uncertain read bases before taking the log of an alignment likelihood ratio. Hudek and Brown sum over possible true bases when scoring ambiguous ancestral sequences. Here the uncertain input is the reference position and the observed input is the query base. [Frith, Wan and Horton, 2010, Equations 7–12](https://doi.org/10.1093/nar/gkq010) · [Hudek and Brown, 2005, Equations 4–6](https://doi.org/10.1186/1471-2105-6-273)

For example, if \(P_j(A)=0.8\), \(q_i=A\), and \(\epsilon=0.02\), then \(e_M(A,j)=0.8(0.98)+0.2(0.02/3)\approx0.7853\).

In the no-substitution check, set the search model's \(\epsilon=0\). Then the emitted query base equals the sampled true base deterministically, and:

\[
e_M(q_i,j)=P_j(q_i).
\]

The main benchmark uses the same search setting \(\epsilon=0.02\) for every query and for both reference scorers. The simulator's substitution rate varies by condition.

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

This is our conditional model for a query segment at a candidate reference start. Frith explains how gap and length probabilities affect local alignment scores. The current background uses Eddy’s geometric length convention. The numerical parameters below are choices for our pilot. [Frith, 2020](https://doi.org/10.1093/bioinformatics/btz576) · [Eddy, 2008, pp. 8–9](https://doi.org/10.1371/journal.pcbi.1000069)

### Alternative model

\(H_1\) generates a nonempty aligned core using the pair-HMM, conditional on a chosen reference start.

If generation attempts to consume beyond the finite reference, it produces an explicit failure outcome. Do not silently renormalize transitions at the boundary.

### Background model

\(H_0\) generates an unrelated DNA segment. It emits a nucleotide from \(f\) and continues with probability \(r\), or stops with probability \(1-r\). Each draw is independent. The length distribution includes zero, and the search scores nonempty segments.

\[
P_{H_0}(q)=
(1-r)r^n
\prod_{i=1}^{n} f(q_i).
\]

The pilot uses \(r=0.99\) for all query lengths. To reproduce the published v1 scores, replace `model.r` with `model.eta = 0.01` in the configuration. Explicit `eta` selects the original null conditioned on at least one emission.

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

The per-base contributions and finish score are

\[
u_M(i,j)=
\log_2\frac{e_M(q_i,j)}{f(q_i)}
-\log_2 r,
\]

\[
u_I(i)=
\log_2\frac{e_I(q_i)}{f(q_i)}
-\log_2 r
=-\log_2 r,
\]

\[
K=\log_2\omega-\log_2(1-r).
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

Reranking Viterbi-selected intervals with Forward is a separate experiment with selection effects. The Forward score describes a fixed segment under the model.

## 11. Weighted indexing

For a word \(s\) of length \(w\) at reference start \(j\):

\[
P(s\mid j)=
\prod_{k=0}^{w-1}P_{j+k}(s_k).
\]

Store an occurrence when its probability reaches the build cutoff for its length.

\[
P(s\mid j)\geq\tau_{\mathrm{build}}(w).
\]

Compute this in log space.

The initial index uses \(P\), not substitution-adjusted emissions. It represents plausible reference words. Exact query matches to those words remain a heuristic when substitutions and indels occur.

### Construction

1. Configure the word lengths and a build cutoff for each length. Use the lowest cutoff we intend to test at that length so one build can serve multiple search settings.
2. Precompute the log probability of each base at each reference position and the maximum log probability at each position. The maxima give an upper bound on the score of any continuation.
3. Visit reference starts in coordinate order. At each start, run one depth-first traversal up to the longest requested length that fits before the end of the reference. Extend the prefix one base at a time and add that base's log probability. Skip zero-probability choices.
4. Whenever a prefix reaches a configured length and meets its build cutoff, append the start position and log probability to the list for that word. Use one Python dictionary for all lengths, with strings such as `"ACG"` as keys.
5. Before extending a prefix, check whether it can still reach a cutoff. For each longer configured length that fits, add the highest available log probability at each remaining position to the prefix score. Stop extending only if this upper bound falls below the build cutoff for every such length. Keep words that meet their cutoff exactly.

Verify on tiny inputs that the dictionary returns the same words and positions as exhaustive enumeration, including threshold equality and cases where a prefix fails the shorter cutoff but qualifies at a longer length.

### Lookup

Select a configured word length and use each query substring of that length as a dictionary key. Filter the returned positions by the search cutoff for that length using the stored log probabilities. A stricter search cutoff reuses the same index. A search cutoff below the build cutoff requires rebuilding.

### Variable-length indexing in Barton et al.

The paper builds one index for arbitrary pattern lengths at a fixed threshold \(\tau=1/z\). Its deterministic construction scans reference starts from right to left and reuses a trie from the next start. It packs qualifying patterns into \(\lfloor z\rfloor\) ordinary strings with per-position endpoints that mark how far a match can extend. A property suffix tree then reports qualifying reference positions. The paper gives \(O(Lz)\) construction time and space and \(O(w+\mathrm{occ})\) reporting time for a word of length \(w\) with \(\mathrm{occ}\) qualifying positions. Our dictionary provides a baseline for testing this approach if profiling warrants it. [Barton et al., Sections 3–6](https://arxiv.org/html/1704.07625v2#S3)

### Conventional comparator

Index exactly one called-reference word per window, without probability filtering.

### Proposed pilot settings

Support lengths \(w\in\{3,5,7,11,13\}\). A common per-base threshold \(\rho\) gives a total word cutoff of \(\rho^w\). The first benchmark uses \(w=11\) with a starting value of \(\rho=0.80\). For that benchmark, build the index at \(0.75^{11}\) so the same index can support the development sweep. Evaluate the other lengths after the first benchmark.

Profile 10,000 regularly spaced reference windows before building large indexes.

Proposed initial build guards:

- Five million occurrences.
- One GiB observed memory increase.

Exceeding a budget must produce an explicit incomplete-build error, not a silently truncated index.

### Persistence

Under ignored `cache/`, save the word strings and their offsets into two packed NumPy arrays containing the positions and log probabilities. Save the cache only after the build completes.

Record input hashes, schema version, alphabet, reference length, index mode, word lengths, build cutoffs, array types, occurrence counts by length, and build time in metadata JSON. Validate the metadata before reuse.

## 12. Seed extension

This search follows the Gapped BLAST pattern of extending word hits without gaps, then running a gapped extension from an aligned pair in a promising segment. Its ungapped dropoff, gapped-extension trigger, and gapped dropoff correspond to our \(X_u\), \(T_u\), and \(X_g\). Our extensions use the pair-HMM log-odds terms from Section 9. The numerical cutoffs are calibrated for those scores on development queries. [Altschul et al., 1997, pp. 3390–3393](https://doi.org/10.1093/nar/25.17.3389)

### Seed lookup and ungapped extension

1. For each query orientation, look up its overlapping words of the selected length. Each seed hit supplies the query and reference coordinates of an exactly spelled word.
2. Start with the score of the seed word as a run of \(M\) states. Extend left and right along its diagonal. Each additional aligned pair contributes its \(u_M\) emission and the transition term \(\log_2 a_{MM}\).
3. On each side, remember the best score reached and its endpoint. Stop that side at a sequence boundary or when the running score is more than \(X_u\) bits below its best score. Combine the best endpoints with the seed, count the seed once, and add \(K\) once to score the completed ungapped segment.
4. Send ungapped segments that meet a minimum completed score \(T_u\) to gapped extension. Use the middle aligned pair of each surviving segment as its anchor, choosing the left middle pair for even lengths. Run gapped extension once per distinct anchor on each strand.

### Gapped extension with the pair-HMM

Initialize both directions at the anchor in state \(M\). Use the same \(M\), \(I\), and \(D\) scores as in Section 9. When going right from state \(X\) to \(Y\), add the original transition \(\log_2 a_{XY}\) and the emission contribution of the new state \(Y\). When going left from \(Y\) to predecessor \(X\), add that same forward transition \(\log_2 a_{XY}\) and the contribution of \(X\). This scores the same path as a left-to-right traversal.

Track the best score at an eligible \(M\) endpoint on each side, starting with zero additional gain at the anchor. Drop a partial state when its score falls more than \(X_g\) bits below that best score. Continue while states can reach further cells within the query and reference bounds. On each side, keep the best \(M\) endpoint and its traceback. Add the two extensions, the anchor's \(u_M\) contribution once, and \(K\) once.

The fixed query length bounds the number of query bases an extension can consume. The score decides where within the query it starts and ends. Reference deletions can extend the reference span without consuming query bases, so the reference extent follows the explored alignment paths.

### Extension settings and verification

Start the development benchmark at \(X_u=8\), \(T_u=12\), and \(X_g=12\), all in log-odds bits. \(X_u\) and \(X_g\) are allowed drops from a running best score. \(T_u\) is the minimum completed ungapped score required to attempt gapped extension. Freeze the selected values before held-out testing.

On small inputs, compare the score of each anchored extension with exhaustive paths through the same anchor with X-drop disabled. Compare that exact anchored result with exact local Viterbi over the same interval to measure the cost of requiring the anchor. Record seed hits, ungapped extensions, anchors that pass the screen, and gapped DP cells. Treat resource limits separately from biological no-hit results.

## 13. Hit reporting

### Ranking and ties

Filter completed alignments by the reporting cutoff. Rank the remaining hits by unrounded Viterbi score from highest to lowest. Break ties by preferring more aligned query–reference pairs, then the smaller reference start, then `+` before `-`. Break any remaining ties by smaller reference end, smaller original-query start, smaller original-query end, and lexicographic CIGAR, in that order.

When Viterbi recurrence branches have equal scores, prefer the neighboring state in `M`, `I`, `D` order, then a fresh start where allowed. Keep the first tied endpoint visited. For exact local Viterbi, visit cells by increasing query prefix length, then reference prefix length. For each anchored extension, visit cells by increasing total query and reference bases consumed from the anchor, breaking ties by increasing query bases consumed. Visit states in `M`, `I`, `D` order within a cell.

Walk the ranked list and deduplicate lower-ranked same-strand hits when both their query and reference intervals substantially overlap a retained hit. Use an overlap threshold of `0.8`, calculated as the overlap divided by the shorter interval length. Report the first five retained hits, or all retained hits if fewer than five qualify.

### Query completion

Write one JSONL record per query in input order, with query ID and length, configuration, `status`, `stop_reason`, `hits`, and the search counts measured so far.

- `status: "complete"` means the search finished under the configured seeding, screening, and X-drop rules. Use `stop_reason: null`. An empty `hits` list means the completed search produced no reportable alignment.
- `status: "incomplete"` means a resource limit interrupted the search. Set `stop_reason` to the specific limit, such as `dp_cell_limit`. Include any alignments scored before the stop in `hits`. Their ranks are provisional.

Each reported hit includes the following fields.

- Strand.
- Query and reference start/end coordinates.
- Viterbi log-odds score.
- Optional Forward segment score.
- Query coverage.
- Alignment length.
- Inserted/deleted bases and gap openings.
- Identity against called reference letters.
- CIGAR and optionally aligned strings.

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

Use the fixed-span simulator for the main benchmark and the HMM-matched generator for diagnostic checks.

### HMM-matched diagnostic

Generate 24 diagnostic queries on development blocks using the search HMM directly, including termination and reference boundary failures. Accept core query lengths of 11–200 bases and record the attempt count and acceptance rate. Use these queries to check search behavior when the generating and scoring assumptions agree.

### Fixed-span stress generation

Start from reference spans of 50, 100, or 200 positions. Sample one latent nucleotide per position from its reference distribution. Walk through the sampled sequence from left to right. At each unprocessed base, choose one of substitution, indel, or copy according to the rates below.

Initial noise settings:

| Setting | Substitution probability | Indel-event probability | Bases per indel |
|---|---:|---:|---:|
| No added noise | 0 | 0 | 0 |
| Moderate | 0.05 | 0.01 | 1 |
| Stress | 0.10 | 0.02 | 3 |

For a substitution, choose uniformly from the other three bases. For an indel, choose insertion or deletion with equal probability. Insert uniform random bases before the current base, then copy that base. For a deletion, skip the specified number of latent bases. If the deletion would run past the source span, copy the current base. Resample a query if it is empty. Record each query base's original reference coordinate or its insertion status. These fixed gap lengths give the main benchmark a different error process from the scoring HMM.

“No added noise” still permits differences from called reference letters through probabilistic reference sampling.

### Development and held-out query sets

1. Partition the reference into consecutive blocks of 10,000 bases and include the final partial block. Shuffle the block IDs with NumPy's default generator and seed 561. Assign the first third, rounded down, to development and the rest to the held-out test. Draw source spans wholly within their assigned blocks. Every search still uses the full reference.
2. For each source span length, use the development starts to find the lower and upper tercile boundaries of mean reference confidence. Apply those same boundaries to test starts to define low, middle, and high confidence.
3. For each combination of source length, noise level, and confidence group, sample 10 distinct starts for development and 20 for the held-out test. This gives 270 development and 540 test queries with known loci. Reverse-complement half the queries in each group and record that change in the truth mapping. Save the generated FASTA and truth manifest for all methods to share.
4. Generate 200 unrelated controls per source-length group in each split, for 600 controls per split. Within a group, sample observed query lengths from the positive queries and draw the bases independently from the background distribution \(f\).

## 15. Baselines and evaluation

### First benchmark protocol

- Use the proposed pair-HMM defaults from Sections 6–8, including the expected reference composition for \(f\). Hold model settings fixed for the first benchmark.
- Tune on development queries in one pass through the following settings, varying one at a time and carrying each selected value forward. Test \(\rho\in\{0.75,0.80,0.85\}\), \(X_u\in\{4,8,12\}\), \(T_u\in\{8,12,16\}\), and \(X_g\in\{10,12,16\}\). For each candidate configuration, start the Viterbi reporting cutoff at zero bits and raise it only enough that at most 1% of development controls yield a hit. Choose the configuration with the best top-1 recovery, breaking ties by fewer gapped DP cells and then by keeping the current setting.
- Run the conventional and weighted seed indexes with the same pair-HMM and extension settings. Calibrate the reporting cutoff for each method using the development controls. To isolate the scoring change, compare the MAP and probabilistic scorers by running exact local Viterbi against the recorded source span for each positive query and measuring aligned-pair precision and recall. Use the independent fixed-span queries for the headline comparison with MAP-reference BLAST.
- For the first benchmark, count a reported hit as recovered if it is on the recorded strand and contains at least 50% of the true aligned query–reference pairs. Use original query coordinates and forward reference coordinates for both simulated truth and reported pairs. Top-1 and top-5 record whether any eligible alignment appears in the corresponding ranks. Also report aligned-pair precision and recall so recovery of a fragment is visible.
- Write one result record per query, including no-hit queries. Record seed counts, whether any seed agrees with the truth, passing anchors, whether any passing anchor is a true aligned pair, gapped DP cells, and the ranked alignments. Report paired recovery differences across methods on the same queries, with uncertainty estimated by resampling source blocks. Time index preparation separately from query search.

### BLAST on the MAP reference

Use the most probable nucleotide at each reference position to write a single FASTA sequence, then run NCBI BLAST+ with the `blastn` task on the same query sets as our method. The supplied confidence values are all above 0.25, so the called sequence is already the MAP sequence under our reference model. Record the BLAST+ version and search settings. Convert reported alignments to the same coordinate and strand conventions, then use the same definition of a recovered locus and count distinct loci for top-k recovery. Report locus recovery, alignment coverage, false-hit rates, and search time, with database preparation timed separately. Compare each method's reporting threshold at a comparable false-hit rate using development controls, then freeze settings for testing. [NCBI BLAST+ task documentation](https://www.ncbi.nlm.nih.gov/sites/books/NBK569839/)

This is an end-to-end comparison with an existing tool. Use the controlled comparisons below to measure how much of any difference comes from the reference probabilities in seeding or scoring.

| Comparison | Effect isolated |
|---|---|
| Hard versus probabilistic reference on identical exact alignment intervals | Effect of reference uncertainty on scoring |
| Conventional versus weighted seeds with the same HMM | Candidate discovery |
| Fixed-interval Viterbi versus Forward | Best path versus summed paths |
| Exact anchored versus seed-anchored Viterbi with X-drop | Losses caused by gapped pruning |
| Exact local versus exact anchored Viterbi on the same intervals | Losses caused by requiring an anchor |
| Complete search variants | Practical overall performance |

Measure:

- Seed recall.
- Anchor recall after ungapped screening, using known aligned query–reference pairs.
- Top-1 and top-5 locus recovery.
- Query coverage.
- Alignment-pair precision and recall.
- False-hit rates on unrelated queries.
- Index size and construction time.
- Peak memory and query latency.
- Seed counts, ungapped and gapped extension counts, and evaluated DP cells.

Because this is local alignment, start-coordinate error alone is insufficient. Report whether a method recovers only a tiny correct fragment or most of the source-derived query.

Completed queries with no reportable hits count as recovery failures. Report incomplete searches as a separate outcome and include them in the denominator of overall recovery as queries without confirmed recovery. Use only completed searches to estimate the false-hit rate on unrelated queries and report that denominator alongside the completion rate.

Use paired comparisons on identical query manifests and report uncertainty, accounting for dependence among overlapping source regions.

## 16. Code structure and commands

```text
src/probalign/
    io.py
    model.py
    dp.py
    index.py
    candidates.py
    search.py
    hits.py
    simulate.py
    evaluate.py
    blast.py
    benchmark.py
    cli.py

tests/
configs/
cache/
results/
```

The implementation uses Python and NumPy. Run the standard-library test suite with `PYTHONPATH=src python3 -m unittest discover -s tests -v`. The tests are also compatible with pytest.

Command-line entry points are described in the [README](../README.md).

```bash
python -m probalign index --config configs/pilot.json

python -m probalign search \
  --config configs/pilot.json \
  --queries queries.fa \
  --output hits.jsonl

python -m probalign simulate \
  --config configs/pilot.json \
  --output benchmark/

python -m probalign evaluate \
  --truth benchmark/test.truth.jsonl \
  --hits hits.jsonl

python -m probalign benchmark \
  --config configs/pilot.json \
  --output results/runs/v1/reproduction
```

The benchmark command runs development tuning, held-out searches, the exact source-span scoring comparison, and the HMM-matched and anchoring diagnostics. See the [BLAST+ setup](../vendor/blast/README.md) for the local baseline.

## 17. Verification milestones

Before the benchmark:

1. Check reference and query parsing, probability normalization, and emissions at \(\epsilon=0\) and \(\epsilon=0.02\).
2. Compare exact local and fixed-interval scores with exhaustive paths on tiny inputs. Include a single match, an insertion, a deletion, and a path with impossible emissions. Recompute finite scores from traceback.
3. Compare the weighted index with exhaustive word enumeration. Include threshold equality, an alternative spelling, and a short word that fails its cutoff while a longer extension passes.
4. Compare bidirectional anchored Viterbi with exact paths through the same anchor with X-drop disabled. Then enable X-drop on a constructed case where a gap causes a temporary score drop. Check both that a loose cutoff recovers the path and that a tighter one prunes it.
5. Run known-locus searches with a direct query, its reverse complement, a gapped query with an intact seed, a repeated locus, and a query with no eligible seed. Check coordinates, CIGAR, deduplication, top-hit order, and completion status.
6. Run the HMM-matched diagnostic and profile index size and search work before the main benchmark. Verify that the optional fixed-interval Forward score is at least exact Viterbi on the same intervals and path set.

## 18. Research foundations

### Probabilistic alignment

- **Durbin et al. (1998), *Biological Sequence Analysis*, Chapter 4.** The match, insertion, and deletion states, Viterbi traceback, and the Forward sum over alternative paths. [Chapter DOI](https://doi.org/10.1017/CBO9780511790492.005)
- **Frith, Wan and Horton (2010), “Incorporating sequence quality data into alignment improves DNA read mapping.”** A precedent for summing over uncertain base identities before taking a log-odds score. Their measured uncertainty is on the read. Our conditional match emission uses the ancestral reference profile as the distribution over the unknown base. [Article](https://doi.org/10.1093/nar/gkq010)
- **Hudek and Brown (2005), “Ancestral sequence alignment under optimal conditions.”** An ancestral DNA precedent for summing over possible true bases and scoring related versus unrelated positions. Their model aligns two inferred ancestors using a phylogenetic tree. We align an observed query to one supplied ancestral probability profile. [Article](https://doi.org/10.1186/1471-2105-6-273)
- **Frith (2020), “How sequence alignment scores correspond to probability models.”** The relationship between pair-HMM transition probabilities, gap scores, and length preferences in local alignment. Sections 8–9 define our conditional segment likelihood ratio and derive its recurrence. [Article](https://doi.org/10.1093/bioinformatics/btz576)

### Seed lookup and extension

- **Altschul et al. (1997), “Gapped BLAST and PSI-BLAST.”** Word hits, ungapped X-drop extension, a score threshold for starting gapped alignment, and bidirectional gapped extension with X-drop. We use this search structure with our pair-HMM log-odds scores. [Article](https://doi.org/10.1093/nar/25.17.3389)
- **Barton et al. (2020), “Indexing weighted sequences: Neat and efficient.”** The criterion for an exact occurrence on a weighted sequence, based on the product of per-position probabilities. We use that criterion in a Python dictionary for selected word lengths. The paper's index uses a property suffix tree for variable-length lookups. [Journal article](https://doi.org/10.1016/j.ic.2019.104462) · [2017 preprint](https://arxiv.org/abs/1704.07625)

**Hamada et al. (2011)** provide related work on quality-aware alignment and posterior decoding. **Blanchette et al. (2004)** provide background on reconstructing ancestral mammalian DNA. The course handout and its dataset description establish which reference data we use. [Hamada et al.](https://doi.org/10.1093/bioinformatics/btr537) · [Blanchette et al.](https://pubmed.ncbi.nlm.nih.gov/15574820/) · [Dataset notes](../data/README.md)

## 19. Remaining decisions

Sections 8–9 specify the v1 scoring objective. Validate the recurrence and traceback against exhaustive small cases, then use the benchmark to assess how the model and search settings affect recovery.

Other proposed choices requiring pilot evidence:

- Substitution and transition parameters.
- Background and null length distributions.
- Seed length and probability threshold.
- Ungapped and gapped X-drop settings and the minimum score for gapped extension.
- Reporting threshold.
- Resource budgets.

The intended contribution is the implementation and controlled evaluation of **weighted candidate discovery combined with probabilistic local alignment for this ancestral genome**.
