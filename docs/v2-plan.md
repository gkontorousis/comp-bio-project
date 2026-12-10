# Probalign V2 plan

**Status.** This plan specifies the V2 search, evaluation, and report. The fixed-setting benchmark, extension-tuning follow-up, and MAP signal and interval-overlap checks are complete. The efficiency ideas in §5 are future work. Record subsequent changes to methods or evaluation here before incorporating them into the implementation or report.

**Development workflow.** Derive design decisions from the project requirements, the research literature, and the evaluation goals. Record approved decisions here before implementing them. Use this plan to define expected behavior and verification checks.

**Report length.** 5–6 pages including references, followed by a 1–2 page appendix. [LaTeX draft](../report/main.tex)

## Abstract

State the problem of locating a concrete DNA query in a reference with uncertainty at each base. Summarize weighted seed lookup, Viterbi extension, and fixed-endpoint Forward ranking. Identify the evaluated span range. Label recovery numbers with their panel, and distinguish the initial four-configuration benchmark from the subsequent tuned comparison.

## 1. Introduction

- **Open with the search problem.** Ask how to find the best local matches for a concrete DNA query in a reference that gives a probability for each base at each position. Motivate the task through comparative genomics. Blanchette et al. inferred about 1.1 million bases around the ancestral *CFTR* locus from sequences of 19 living mammals and estimated how confidence varied across sites. Explain that our evaluation uses a 604,466-base boreoeutherian fragment with per-position confidence values. [Blanchette et al., pp. 2412–2415](https://doi.org/10.1101/gr.2800104) · [Course dataset description](../data/README.md)
- **Make the loss of information concrete.** Use Becker et al.’s `TAGT` consensus and its plausible alternative `TAGG`. An exact lookup for `TAGG` misses that occurrence when only `TAGT` is stored. If another seed reaches the region, the probability of `G` can still inform the alignment score. Briefly explain why ambiguous assembly consensus is another use case, and distinguish uncertainty from sequencing or assembly from population polymorphism, where different alleles genuinely occur among individuals. [Becker et al., Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10124968/) · [Howison et al., §§1–2](https://doi.org/10.1093/bioinformatics/btt525)
- **Tie the search stages to prior work.** Explain why finding related segments is the objective even when the full sequences have unrelated flanks. Connect short word hits to BLAST, score-triggered gapped extension to Gapped BLAST, and the extension stopping rule to work on DNA X-drop. Use Barton’s weighted occurrence criterion to explain how plausible spellings enter seed lookup. [Frith, 2020, §§6 and 7.5](https://doi.org/10.1093/bioinformatics/btz576) · [Altschul et al., 1990](https://pubmed.ncbi.nlm.nih.gov/2231712/) · [Altschul et al., 1997](https://doi.org/10.1093/nar/25.17.3389) · [Zhang et al., §2](https://doi.org/10.1089/10665270050081478) · [Barton et al., §2](https://arxiv.org/abs/1704.07625)
- **Connect the reference to sequence profiles.** A profile derived from a multiple sequence alignment assigns a distribution over letters to each alignment column. Our reference also supplies a distribution at each position. Family profiles summarize variation across related sequences, and our distributions express uncertainty about the bases of one inferred ancestor. Introduce our DNA profile HMM with position-specific match emissions and gap transitions shared across positions. Use Durbin’s globin search as a concrete precedent for database search with a profile and Eddy’s Pfam experiments as a precedent for calibrating profile search scores. [Durbin et al., §§5.2–5.4 notes](../references/paper-overviews/durbin-1998.md#what-this-means-for-our-ancestral-reference) · [Eddy, 2008, Figs. 2–5 notes](../references/paper-overviews/eddy-2008.md#what-eddy-tested)
- **Connect base uncertainty to alignment uncertainty.** Use quality-aware read alignment as precedent for using a distribution over the true base in scoring. In this project that distribution comes from the reference. Then explain why a locus may admit several plausible paths, such as alternative gap placements in a repeat. Cite Durbin for summing path likelihoods during search and Hamada et al. for analyzing alternative paths after gapped X-drop in LAST. Introduce Viterbi for candidate generation and traceback and Forward for ranking, with the profile HMM details in Methods. [Frith et al., 2010, Eqs. 7–12](https://doi.org/10.1093/nar/gkq010) · [Hamada et al., 2011, §§2.1–2.4 and §2.6](https://doi.org/10.1093/bioinformatics/btr537) · [Durbin et al., §4.5 notes](../references/paper-overviews/durbin-1998.md#what-viterbi-forward-and-forwardbackward-compute)
- **Close with the baseline and study questions.** Cite Hudek and Brown for the single-base comparator and introduce `blastn` on the most probable reference sequence as the end-to-end baseline. Ask whether weighted seeds recover more loci and whether Forward improves recovery at comparable false-hit rates. Ask how the end-to-end differences depend on source confidence and how recovery, accuracy, completion, and search work change for source spans up to 10,000 bases. [Hudek and Brown, Methods, PDF pp. 9 and 12](https://doi.org/10.1186/1471-2105-6-273)

## 2. Methods

### 2.1 Local alignment to a reference profile

**Inputs.** The reference may be a raw DNA sequence or single-record FASTA. Require exactly one finite confidence value in `[0,1]` per reference position. Queries are nonempty FASTA records with unique IDs. Both are normalized to uppercase DNA with alphabet `A,C,G,T`. Search each query as supplied against the reference as supplied. This evaluation uses a single orientation, with coordinates relative to the supplied fragment. [Dataset notes](../data/README.md)

**Reference and substitution model.** At reference position $j$, let $r_j$ be the called base, meaning the letter supplied in the reference sequence file, and $c_j$ its confidence. The probability matrix has one row per reference position in `A,C,G,T` order. Set $P_j(r_j)=c_j$ and $P_j(b)=(1-c_j)/3$ for each other base. The scorer treats positions independently.

The **MAP base under this profile** is $\arg\max_b P_j(b)$. It equals the supplied call whenever $c_j>0.25$, since the alternative bases each have probability $(1-c_j)/3$. This dataset has minimum confidence 0.39, so the MAP reference and the supplied reference have the same sequence. Here MAP describes how we collapse the supplied profile. Maximum likelihood would instead choose the ancestral base that maximizes the likelihood of the observed data given that base. [Dataset notes](../data/README.md)

For a possible true ancestral base $b$, the substitution model assigns $E(a\mid b)=1-\epsilon$ if $a=b$ and $\epsilon/3$ otherwise. A paired column uses

$$
e_M(q_i,j)=\sum_{b\in\{A,C,G,T\}} P_j(b)E(q_i\mid b)
=P_j(q_i)(1-\epsilon)+(1-P_j(q_i))\epsilon/3 .
$$

The default is $\epsilon=0.02$. The reference profile describes uncertainty about which base was present. The substitution model describes how that base can produce the observed query letter. With $\epsilon=0$, the query letter given a true base is deterministic and $e_M(q_i,j)=P_j(q_i)$. For a `C` call at confidence 0.60 and a query `G`, the default emission is $(0.40/3)(0.98)+(1-0.40/3)(0.02/3)\approx 0.1364$. [Frith, Wan, and Horton notes](../references/paper-overviews/frith-2010.md) · [Hudek and Brown, Eqs. 4–6](https://doi.org/10.1186/1471-2105-6-273)

In the report, use the match-emission equation and worked example to explain the two sources of variation. The simulated query generator has its own edit rates, described in [Evaluation](#3-evaluation-protocol).

### 2.2 Alignment and background models

**DNA profile HMM.** Index the states by reference position. Match state $M_j$ pairs a query base with position $j$ using $e_M(q_i,j)$. Insertion state $I_j$ emits a query base from $f$ after position $j$ without advancing the reference. Deletion state $D_j$ skips position $j$ and emits no query base. A path starts and terminates in a match state, so gaps are internal. Direct insertion-to-deletion and deletion-to-insertion transitions have zero probability. [Durbin et al., §§5.2–5.3 notes](../references/paper-overviews/durbin-1998.md#what-this-means-for-our-ancestral-reference)

**Transition assumptions.** Use fixed, hand-chosen probabilities for the benchmark. Separate gap opening from gap extension, following the profile-HMM formulation of affine gap costs. A constant extension probability gives geometric gap lengths, a model also used by Hudek and Brown in their ancestral alignment simulations. These references support the model structure. The specific values below express a preference for infrequent, short gaps. [Eddy, Fig. 1A](https://doi.org/10.1371/journal.pcbi.1000069.g001) · [Hudek and Brown, “Generating random data sets”](https://doi.org/10.1186/1471-2105-6-273)

Mammalian comparisons motivate this preference. The human–chimpanzee genome comparison reported about 5 million indel events and 35 million single-nucleotide changes. Among fully covered insertions, 45% were one base and 96% were shorter than 20 bases. Human–mouse BLASTZ shows how to encode the preference in a search score. It charged $400+30k$ for a gap of length $k$, so creating a gap incurred a larger cost than extending it by one base. Use these studies to motivate the scoring preference qualitatively. The transition probabilities below are fixed assumptions for our benchmark. [Chimpanzee Sequencing and Analysis Consortium, 2005, Abstract and “Insertion and deletion events”](https://www.nature.com/articles/nature04072) · [Schwartz et al., 2003, p. 104](https://doi.org/10.1101/gr.809403)

- From `M`, open an insertion or deletion with $\alpha_I=\alpha_D=0.005$, terminate with $\omega=0.01$, or stay in `M` with probability $1-\alpha_I-\alpha_D-\omega=0.98$. The two gap-opening probabilities sum to 0.01 per departure from `M`.
- In a gap of type $g$, extend with $\beta_g=0.30$ or return to `M` with $1-\beta_g=0.70$. The length of a gap once opened has probability $(1-\beta_g)\beta_g^{k-1}$ at length $k\ge 1$ and mean $1/(1-\beta_g)\approx 1.43$ bases. Share the same gap-opening and extension settings across reference positions and use them for both gap types.
- Set $f(b)$ to the mean of $P_j(b)$ over all reference positions. The scorer requires positive background frequencies. Use the same background frequencies for MAP and probabilistic scorers in controlled comparisons. [Durbin et al., Chapter 4 notes](../references/paper-overviews/durbin-1998.md)

**Why the transitions are fixed.** Baum–Welch can estimate expected transition counts when the paths through the model are unknown. For this conditional alignment model, it would need training queries with credible homologous reference regions. The supplied ancestral bases and confidences describe which nucleotide is plausible at each position. They supply no observations of gaps or endpoints in homologous queries. The available query paths are generated for the benchmark, so fitting to them would reflect the simulator’s edit process. Keep the transition settings fixed across the controlled comparisons and calibrate the reporting cutoffs separately. [Durbin et al., §3.3, “Estimation when paths are unknown”](https://doi.org/10.1017/CBO9780511790492.004) · [Dataset notes](../data/README.md)


**Profile HMM transitions.**

![Profile HMM with Begin and End connected to all three visible match states and ellipses marking additional columns](figures/profile-hmm.svg)

Squares pair a query and reference base, diamonds insert query bases, and circles skip reference bases. The ellipses and dashed arrows show where the pattern continues. For example, $D_{j+2}$ can extend the deletion to $D_{j+3}$ or return to a match at $M_{j+3}$. The teal arrows show that a local path can begin at any eligible match state and end from any eligible match state, including in the omitted columns. This keeps insertions and deletions internal to the aligned segment. The termination probability is $\omega$, and the match-to-match probability is $a_{MM}=1-\alpha_I-\alpha_D-\omega$. [Durbin et al., Fig. 5.2](../references/paper-overviews/durbin-1998.md#what-this-means-for-our-ancestral-reference) · [Eddy, 2008, Fig. 1](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000069#pcbi-1000069-g001)

**Background likelihood.** Both $H_1$ and $H_0$ assign likelihoods to the same observed query segment $q$, with the reference profile $P$ supplied. The alternative $H_1$ models an aligned core from a reference start $j_0$, using the emissions and transitions along the path and its termination. Only in-bounds paths count. The background $H_0$ draws bases independently from $f$. It scores the query segment, whose length $n$ may differ from the full input query length.

$$
B(q)=(1-r)r^n\prod_{i=1}^n f(q_i).
$$

Use $r=0.99$ as the proposed continuation probability. This geometric distribution includes zero and has expected length 99 bases. The search scores nonempty segments. Full input query length affects how many candidate segments can yield a chance hit and belongs in the calibration analysis. [Eddy notes](../references/paper-overviews/eddy-2008.md#what-the-background-model-includes) · [Frith, 2020, §§4.2 and 5.3](https://doi.org/10.1093/bioinformatics/btz576)

**Geometric background model.**

![Background state with an emission loop of probability r and an exit of probability one minus r](figures/background-hmm.svg)

Each loop emits one query base from $f$. Taking the exit immediately produces a segment of length zero. Use the resulting background likelihood as the denominator for the same segment scored by the profile HMM.

**Path likelihood.** Let $H_1$ be the DNA profile HMM alignment model defined above. Let $L(A;C)=P_{H_1}(q,A,\mathrm{End}\mid P,j_0)$ be the joint likelihood of a candidate's query segment $q$, alignment path $A$, and termination, conditional on the reference profile $P$ and candidate reference start $j_0$. The path score is $\log_2[L(A;C)/B(q)]$ in bits. The unaligned flanks are outside this segment score.

**Main report.** Use the diagram to explain state consumption and termination. Identify $H_1$ as our profile HMM alignment model when introducing the path likelihood, define the background likelihood, and give the two segment log-odds equations in §2.4. Describe the seed anchor, X-drop, and endpoint rules as part of the search method. Cite Durbin for the standard Viterbi and Forward algorithms. [Durbin et al., §4.2, pp. 87–88](https://doi.org/10.1017/CBO9780511790492.005)

**Dynamic programming details for implementation.** Keep the per-state score decomposition, finish term, recurrences, and initialization rules in this plan as implementation guidance.

With this null, the contribution from a paired column is $u_M(i,j)=\log_2[e_M(q_i,j)/f(q_i)]-\log_2 r$. For an insertion it is $u_I=-\log_2 r$, since its emission and the background letter probability are both $f(q_i)$. A deletion contributes its transitions and consumes no query base. Add the finish term $K=\log_2\omega-\log_2(1-r)$ once.

Let $a_{XY}$ be the probability of moving from state $X$ to state $Y$. At consumed-prefix indices $(i,j)$, the Viterbi recurrence is

$$
\begin{aligned}
M_{i,j} &= u_M(i,j)+\max\{\mathrm{start}_{i,j},\ M_{i-1,j-1}+\log_2 a_{MM},\ I_{i-1,j-1}+\log_2 a_{IM},\ D_{i-1,j-1}+\log_2 a_{DM}\},\\
I_{i,j} &= u_I+\max\{M_{i-1,j}+\log_2 a_{MI},\ I_{i-1,j}+\log_2 a_{II}\},\\
D_{i,j} &= \max\{M_{i,j-1}+\log_2 a_{MD},\ D_{i,j-1}+\log_2 a_{DD}\}.
\end{aligned}
$$

Initialize borders and impossible moves to $-\infty$ and compute in float64 log space. The local start term is zero at any eligible paired cell. Fixed-endpoint scoring allows it only at $(1,1)$ and must end at the last paired cell of both slices. With other starts disabled and the maximum replaced by base-2 log-sum-exp, the fixed-endpoint recurrence gives Forward.

### 2.3 Weighted seed lookup and extension

**Index.** At reference start $j$, the probability of a contiguous word $s$ of length $w$ is $\prod_{k=0}^{w-1} P_{j+k}(s_k)$. The index stores a word if this product meets the build cutoff for its length, normally $\rho_{\mathrm{build}}^w$. Use the reference probabilities $P$ for seeds. A query word must match the spelling exactly and consumes one reference position per letter. Substitution emissions and gaps enter during extension.

- Build the index by walking prefixes in log space from each reference start. The most probable remaining bases give an upper bound on each possible completion. Prune only when the bound misses the cutoff for every remaining configured length. A prefix can fail the cutoff at one length and still qualify at another.
- The dictionary uses DNA strings as keys and shares one lookup across configured lengths. The cache stores words and offsets into packed arrays of reference positions and log probabilities. For a search at length $w$, keep weighted postings whose probability is at least $\rho_{\mathrm{search}}^w$. The index must cover that length and its build cutoff must be at or below the search cutoff. The called-reference comparator indexes one called word per window with no probability filter.
- Cache complete indexes as `.npz` files under the configured cache directory. Identify them by input hashes, schema, alphabet, reference length, mode, word lengths, and cutoffs. Index profiling samples up to 10,000 starts. The build defaults cap occurrences at 5 million and the observed process peak-memory increase at 1 GiB. A failed build leaves no truncated cache. This dictionary uses Barton’s weighted occurrence criterion. Barton’s property-suffix-tree index supports arbitrary lengths at a single fixed occurrence threshold. [Barton et al., §§2–6](https://arxiv.org/abs/1704.07625)

In the main report, state the weighted occurrence rule and explain pruning in one sentence. Give the [index construction pseudocode](#weighted-index-construction) in the appendix.

**Ungapped extension.** Look up overlapping words from the query in its supplied orientation. Re-score each seed using the profile HMM log-odds from §2.2. A seed of length $w$ contributes $w$ paired-column terms $u_M$ and $w-1$ transitions $\log_2 a_{MM}$. Extend along the same diagonal on each side, adding $u_M+\log_2 a_{MM}$ per pair. Stop a side when it reaches a sequence boundary or drops more than $X_u$ bits from its best score. Combine the seed, both sides at their best endpoints, and the finish term $K$ once. Pass the resulting segment if its completed ungapped score meets $T_u$. Use the middle paired column of the full ungapped segment as the anchor, choosing the left-middle pair for even lengths. Run gapped extension once per distinct pair of anchor coordinates.

**Gapped extension.** Anchored Viterbi fixes that single paired column and extends in both directions. A right step uses the forward transition into the next state. A left step uses the original forward transition from the predecessor to the current state. Charge the state being added on each side and count the anchor emission and finish term once in the final score. On each side, keep the best eligible `M` endpoint and prune a partial state when it falls more than $X_g$ bits below the best endpoint score. The anchor itself is an eligible endpoint with zero extension gain. The two retained paths give one candidate interval pair and a traceback for that anchor. Deletions can consume reference bases without consuming query bases, so the reference extent follows the explored path.

**First benchmark settings.** Build and search 11-mers at $\rho=0.75$. This requires the geometric mean of the eleven probabilities for the proposed spelling to reach 0.75, or equivalently their product to reach $0.75^{11}\approx 0.04224$. An uncertain base among confident neighbors can admit an alternate spelling. If even the called word falls below the cutoff on this reference, every spelling at that start is excluded. The called-seed comparator still indexes the called word there. Use $(X_u,T_u,X_g)=(12,16,16)$ bits, and calibrate the final reporting cutoff separately. Use the same candidate generation for the ranking comparison. In the report, show one qualifying alternate spelling and a seed-to-anchor example.

**Tuned comparison settings.** The follow-up selected $(X_u,T_u,X_g)=(16,32,32)$ bits for weighted seeds with Forward ranking. Use the original settings as the paired Probalign comparator on the follow-up panel. Both settings use the same 11-mer index, seed cutoff, HMM, ranking procedure, and original span-specific work caps. [Frozen selection](../results/v2/runs/extension-tuning/frozen-selection.json)

### 2.4 Forward ranking of candidate intervals

**Search and reporting pipeline.**

![Weighted seed lookup, ungapped X-drop, anchored Viterbi, fixed-endpoint Forward, and ranked hits](figures/search-pipeline.svg)

Viterbi uses the anchor to propose interval endpoints and a traceback. Forward holds those endpoints fixed and allows paths that bypass the anchor.

**Precedent in HMMER3.** Cite Eddy for the use of inexpensive screening before full Forward scoring. HMMER3 uses ungapped and gapped score filters to reject profile–sequence comparisons. Here weighted seeds and the ungapped extension cutoff determine which anchors receive gapped extension. Anchored Viterbi defines the intervals for Forward, and the primary design scores every distinct proposed interval. [Eddy, 2011, Fig. 4 and “The HMMER3 acceleration pipeline”](https://doi.org/10.1371/journal.pcbi.1002195.g004)

**Precedent in LAST.** Hamada et al. run Forward–Backward within the dynamic programming region explored by gapped X-drop, keeping the gapless core fixed. They use the resulting marginal probabilities to choose an alignment for a read at a candidate location. Probalign uses the gapped extension's endpoints to define the intervals and sums over paths between them with Forward to rank locations. [Hamada et al., 2011, §§2.3–2.6, pp. 3086–3087](https://doi.org/10.1093/bioinformatics/btr537)

**Candidate scoring.** Every interval pair produced by gapped extension is eligible for fixed-endpoint Forward in the primary search. Within each query, group anchored extensions by their query start, query end, reference start, and reference end. Different anchors can give the same four endpoints with different gap placements. Make one candidate per endpoint group and retain the traceback with the highest unrounded anchored Viterbi path score. On an exact tie, prefer more aligned pairs, then lexicographically smaller CIGAR. Compute Forward once for that group. Both rankers use the same candidate and representative traceback. Score candidates before applying the final reporting cutoff, sorting, overlap deduplication, or top-five limit. Forward uses all permitted paths through the two slices from their first paired column to their last, including paths that bypass the anchor or cross cells pruned during Viterbi extension. Rank and filter by the unrounded Forward score. Report the representative anchored path score and CIGAR. [Durbin et al., §§4.2 and 4.5 notes](../references/paper-overviews/durbin-1998.md#what-viterbi-forward-and-forwardbackward-compute)

**Measuring Forward work.** Score every distinct candidate interval pair produced in the first benchmark. For a query span $n$ and reference span $m$, count $nm$ DP cells, with one cell per query–reference coordinate including all state updates. Count shared scores for identical endpoints once. Record total Forward cells and time for each query.

For score-only Forward, keep the current and preceding DP rows. This computes the same sum over all allowed paths with DP storage linear in the reference interval length. Verify the score against the dense recurrence on small cases. A 10,000-by-10,000 interval pair still takes 100 million cell evaluations, so measure search time separately from memory use. [Eddy, 2011, “The HMMER3 acceleration pipeline”](https://doi.org/10.1371/journal.pcbi.1002195)

Break score ties by more aligned pairs, smaller reference start, then smaller reference end, query start and end, and lexicographic CIGAR. Walk the ranked list and drop a hit if both its query and reference intervals overlap an already retained hit by at least 80% of the shorter interval on each axis. Return up to five distinct hits by default.

**Scoring equations for the main report.** For a candidate $C$ with fixed query and reference endpoints, use Eddy’s log-odds formulation with the segment likelihoods defined in §2.2. Let $\mathcal A(C)$ contain the allowed paths with those endpoints, starting and ending in a match state. Both scores use the same background likelihood $B(q)$ for the candidate's query segment. [Eddy, 2008, pp. 2–3](https://doi.org/10.1371/journal.pcbi.1000069)

$$
\begin{aligned}
S_{\mathrm V}(C) &= \log_2 \frac{\max_{A\in\mathcal A(C)}L(A;C)}{B(q)},\\
S_{\mathrm F}(C) &= \log_2 \frac{\sum_{A\in\mathcal A(C)}L(A;C)}{B(q)}.
\end{aligned}
$$

- The first equation defines exact fixed-endpoint Viterbi. In the search, anchored Viterbi with X-drop proposes the endpoints and supplies the path whose score and CIGAR are reported.
- Forward uses all paths in $\mathcal A(C)$, including paths that bypass the anchor. Several plausible paths can collectively raise a candidate’s score even when its best path is weaker. With the same allowed paths, $S_{\mathrm F}(C)\ge S_{\mathrm V}(C)$. The [follow-up diagnostic](v2-optional-follow-ups.md#forward-computation-and-alignment-output) uses that shared path set.

### 2.5 Output and coordinates

**Output.** Write one JSONL record per input query with ID, length, configuration, completion status, stop reason, work counters, and hits. TSV is a derived view. Each hit includes strand, intervals, Forward ranking score, Viterbi path score, query coverage, alignment length, identity against the called reference, inserted and deleted bases, gap openings, and CIGAR. Query coverage is aligned query span divided by full query length. Called-reference identity divides identical pairs by all alignment columns.

Intervals are zero-based and half-open in the supplied query and reference fragment. Every reported hit has strand `+`. The CIGAR traverses both sequences as supplied. `M` includes matches and substitutions, `I` consumes query bases only, and `D` consumes reference bases only.

A completed search can produce an empty hit list. A resource-limited search reports `status: "incomplete"` with a specific stop reason and may return provisional hits.

## 3. Evaluation protocol

**Open the report's evaluation with why we simulate queries.** The supplied ancestral reference gives a probability distribution per position. To measure how often a search finds the correct locus and how accurately it aligns the bases, we need queries with independently known origins and pairings. The simulator picks a source interval first, generates a query from it, and records the locus and the mapping from query bases back to reference positions. Use the same queries and truth for all methods. Sample ancestral bases from the supplied reference distributions, then apply an edit process defined independently of the profile HMM used for scoring. This lets us control confidence, span, and edit level while measuring robustness beyond the scorer's own transition and substitution assumptions. [Hamada et al., §3.1.2 and Fig. 2, for evaluation with simulated reads of known origin](https://doi.org/10.1093/bioinformatics/btr537)

### Benchmark panels and search limits

**Source-block split.** Divide the reference into nonoverlapping 20,000-base blocks, including the final partial block. Shuffle the list of block IDs with Python's `random.Random(561)`, starting from reference order. Assign the first third rounded down to development and hold out the remainder. Shuffling spreads both sets of query sources across the fragment so each can sample variation in confidence and sequence composition along the reference. Draw each source span entirely inside its assigned block to keep development and held-out source positions disjoint. The 20,000-base block size leaves room for multiple starts even at a 10,000-base source span. All queries search the full reference in its supplied order. Save the block assignments with the benchmark inputs.

**Confidence strata.** Define source confidence as the mean called-base confidence over the source span before edits. For each span length, compute that mean at every eligible development start and sort the values. For $N$ eligible starts, use the sorted values at zero-based indices $\lfloor(N-1)/3\rfloor$ and $\lfloor2(N-1)/3\rfloor$ as the two boundaries. Values below the first boundary are low, values at or above the second boundary are high, and the middle group lies between them. Apply the frozen boundaries for that length to held-out starts. Draw comparable numbers of loci from each group, and compare low- and high-confidence results explicitly. For each length and group, sample uniformly among eligible unused starts within a block, drawing from distinct eligible blocks before returning to a block for another start. Record the source confidence and block with each query.

**Describe the eligible and sampled spans.** For each span length, split, and confidence group, summarize the distribution of mean source confidence separately for all eligible spans and for the selected source spans. Report the median and both quartiles (the 25th and 75th percentiles), the span count, and the number of distinct source blocks represented. Count each source interval once, even when it supplies queries for multiple edit conditions. Summarize the eligible and sampled distributions side by side in the main Evaluation section to characterize the benchmark inputs. Give the full breakdown in the appendix.

**Sampling feasibility.** The eligibility check on the supplied confidence file covered all five planned source span lengths from 100 to 10,000 bases. Every confidence group in every length and split has enough distinct eligible starts to meet the planned sampling counts. At 10,000 bases, the development confidence boundaries are approximately 0.925 and 0.939. The held-out set has eligible low-confidence spans in 12 blocks, middle-confidence spans in 13 blocks, and high-confidence spans in 10 blocks. A block can contribute to more than one group. Report this check in the main Evaluation section to establish which loci are available for sampling. Give the eligibility counts by length, split, and confidence group in the appendix. [Course dataset description](../data/README.md)

**Independent query simulator.** For each source span, sample one latent base from each reference position. Walk the sampled sequence with the following edit process. At each unprocessed base, either copy, substitute to one of the other three bases uniformly, or trigger an indel. The three conditions use the following substitution probability, indel-event probability, and bases per indel.

- **No added edits** uses `0, 0, 0`. Sampling the reference profile can still differ from the called sequence.
- **Moderate** uses `0.05, 0.01, 1`.
- **Stress** uses `0.10, 0.02, 3`.

An indel is equally likely to insert or delete. An insertion draws uniform bases before the current base, then copies it. A deletion skips the chosen number of latent bases. When a deletion would run past the span, the simulator copies the current base. Redraw an empty query. Record observed length, source span, source block, RNG seed, latent bases, strand, edit path, and the original-query-to-reference mapping, with inserted bases marked separately.

**Source spans and sample sizes.** Use 100-, 500-, 1,000-, 5,000-, and 10,000-base source spans. The observed query length can differ from the source span after indels. The archived benchmark used 10 development loci per span and confidence group. It used 20 held-out loci per group through 5,000 bases and 8 per group at 10,000 bases after the feasibility pilot. Each locus supplied three independently generated queries, one per edit condition, for 450 development and 792 held-out positives. All queries used the supplied reference orientation. Each split included 200 unrelated controls per span. Control bases were drawn independently from $f$, with lengths sampled from observed positives in the same span group. All methods shared the frozen query panel. [Benchmark manifest](../results/v2/benchmark/queries/manifest.json)

**Roles of the development panels.** In the report, distinguish simulated positives with known source loci from unrelated controls drawn from the background distribution. The first V2 benchmark used development positives to measure long-span feasibility and set the panel sizes and work caps. It used development controls to calibrate the final hit-reporting score cutoff for each configuration. The seed and extension score settings stayed fixed during the benchmark. See [the calibration procedure](#empirical-reporting-calibration).

**Long-span feasibility runs.** Begin with a small development run at 5,000 and 10,000 bases that covers the confidence groups and edit conditions. Include length-matched controls. Record seed hits, ungapped pairs, gapped extension cells, distinct candidates, Forward cells, runtime, peak memory, and completion. Use the measured work to confirm practical panel sizes. If necessary, use smaller balanced positive counts at the longer spans and retain the 10,000-base cohort. Freeze the counts before running the held-out searches.

**Candidate generation limits.** The feasibility pilot began with per-query caps of 100,000 seed hits, 5 million ungapped pairs, and 1 million gapped extension DP cells. The frozen design kept those caps through 1,000 bases. At 5,000 bases the caps were 100,000 seed hits, 20 million ungapped pairs, and 8 million gapped cells. At 10,000 bases they were 100,000, 80 million, and 16 million, respectively. Both completed experiments used these caps for all Probalign comparisons within a span. A cap stop marks the search incomplete. In completed searches, score every distinct proposed interval pair with Forward. [Frozen design](../results/v2/benchmark/frozen-design.json)

**Report placement.** In the main Evaluation section, define search completion and state how incomplete searches count toward recovery. Give the numerical caps, work-counting rules, stop reasons, and treatment of provisional hits in the appendix.

### Empirical reporting calibration

**Parameter being calibrated.** Set a final reporting score cutoff for each end-to-end search configuration. Use the Forward segment log-odds for Forward ranking, the anchored Viterbi path log-odds for Viterbi ranking, and the BLAST bit score for MAP-reference BLAST. Calibrate the called-seed and weighted-seed searches separately because they can produce different candidates even when they use the same Forward scorer. Fix the profile HMM parameters, word length, seed cutoff, and extension settings $(X_u,T_u,X_g)$ before this step.

**Purpose.** A lower reporting cutoff can recover more true loci and admit more chance hits. Choose a comparable false-hit target for the methods so differences in recovery can be interpreted alongside their willingness to report hits. The 1% target means that at most 1% of completed unrelated development queries produce any reported hit. This is an empirical fraction per search. A BLAST E-value describes the expected count of chance hits in its search space. [Eddy notes, Figs. 4–5](../references/paper-overviews/eddy-2008.md#what-our-calibration-can-establish)

**Procedure.** Run each search configuration on the same length-matched unrelated development queries. For each completed search, record the best candidate score before the final reporting cutoff. Record $-\infty$ for a completed search with an empty candidate list. With $N$ completed controls, allow at most $k=\lfloor0.01N\rfloor$ to have any hit. Sort the best scores from highest to lowest. If at least $k+1$ scores are finite, place the cutoff immediately above the $(k+1)$th score so that scores equal to that boundary fail. Otherwise, all finite candidate scores can pass. Record the number of completed controls and those with hits, select nearby operating points on development data, and freeze the cutoffs before held-out evaluation. Collect more development controls if the counts near the operating point are too sparse.

**One cutoff across spans.** Both experiments pooled completed development controls across span groups to set one cutoff per configuration. Report the realized false-hit rate and completion overall and by span alongside true-locus recovery. In the tuning panel, for example, 11 of the tuned method's 14 false hits came from the 200 controls matched to the 10,000-base group. Length-specific calibration remains a possible follow-up. [Tuning summary](../results/v2/runs/extension-tuning/summary.json)

**Check the frozen cutoffs.** Draw the held-out controls independently using the same length-matching procedure and background model as for development controls. Search the same full reference with the frozen cutoffs. Use the held-out sample to estimate the false-hit rates at which we compare true-locus recovery. Report those rates alongside recovery so readers can see how closely the methods' measured rates match.

### Recovery and work measures

**Source-locus recovery.** Let $T$ be the simulator’s original reference interval before edits and $H$ the reference interval of one reported hit in the supplied orientation. Count the locus as recovered by that hit when $|H \cap T|/|T| \ge 0.75$, using zero-based, half-open intervals. Bases of $H$ outside $T$ contribute zero overlap. Top-1 uses the first reported hit. Top-5 requires at least one of the first five hits to meet the threshold individually. A completed search with no reported hit scores zero.

**Reciprocal coverage check.** Rescore the saved hits with the additional requirement $|H \cap T|/|H| \ge 0.75$. This checks whether a method benefited from reporting an interval much wider than the source. Use the original source-coverage rule for the primary comparison. [Coverage audit](../results/v2/benchmark/map-signal.json)

**Aligned-pair accuracy.** For the top reported hit, compare the set $A$ of query–reference coordinate pairs in its traceback with the simulator’s true pair set $G$. Report pair precision $|A \cap G|/|A|$ and pair recall $|A \cap G|/|G|$ as separate fractions. These metrics evaluate the placement of individual bases, including how gap placement changes the pairings.

**Other measures.** Seed recovery requires at least one seed whose full set of pairs agrees with the truth. Anchor recovery requires at least one passing anchor that is a true pair. Incomplete searches stay in the overall recovery denominator without confirmed recovery. The false-hit rate uses completed unrelated controls and counts the fraction with at least one hit. Record completion alongside that denominator.

Count the distinct reportable hits per completed control search, including zero for a completed search without hits. Report this mean as well as the fraction with a hit. Count gapped extension and Forward cells separately, and time index or database preparation separately from search. Include index size, peak process memory, and per-query times where they help interpret scaling. Use paired source-block bootstrap intervals for recovery differences where the sample supports them.

**Grouped estimates.** Compute recovery, aligned-pair accuracy, and completion by source span and confidence group. Match span and edit condition when comparing recovery gains across confidence groups. Pair methods on the same queries and resample by source block for uncertainty estimates so overlapping spans and repeated edits at one locus stay together.

### Extension tuning evaluation

Use positives from the original development blocks to screen candidate coverage and work, then to select among the finalists by Forward-ranked top-1 recovery. Use the same 500 background controls to calibrate each finalist and MAP-reference BLAST at the 1% development target. The follow-up evaluates the frozen original and tuned settings and BLAST on a new sample of 189 positives and 1,000 controls. The positives reuse the original held-out blocks and exclude previously sampled starts at the same span. Different starts can overlap, so paired uncertainty is estimated by resampling source blocks. A search that hits a work cap counts as incomplete even when it has already proposed a qualifying interval. Report those intervals as provisional diagnostic outcomes. Give the tuning grid and selection rules in the appendix. [Extension parameter selection](#extension-parameter-selection) · [Held-out manifest](../results/v2/runs/extension-tuning/held-out/manifest.json)

## 4. Results

Introduce each test where its results appear. State which queries it uses, what changes, and what is held fixed, then give the measured outcome. The full held-out positive panel from §3 crosses the five source spans (100, 500, 1,000, 5,000, and 10,000 bases) with low, middle, and high mean source confidence and the no-added-edits, moderate, and stress conditions. Use the frozen reporting cutoffs and the 75% source-interval coverage rule for end-to-end recovery. Show sample sizes and report paired differences with source-block uncertainty intervals where the data support them.

**False-hit rates alongside recovery.** Check the frozen cutoffs on the same held-out unrelated-query panel for the four configurations: weighted seeds with Forward, called-reference seeds with Forward, weighted seeds with Viterbi, and MAP-reference BLAST. Alongside recovery at the primary and nearby cutoffs, report the observed fraction of completed control searches with any hit and the mean distinct hits per completed search, overall and by matched span group. Give counts of completed searches, searches with hits, and distinct reported hits in the appendix.

### End-to-end recovery against MAP-reference BLAST

- **Test.** Search the full held-out positive panel with both methods so the same runs supply the overall comparison and the detailed breakdown below. Run weighted-seed Probalign with Forward ranking on the probabilistic reference and NCBI `blastn` on the FASTA formed by choosing the most probable base at each position. Use each method's frozen reporting cutoff and compare recovery alongside the realized false-hit rates. Give the BLAST commands in the appendix. [Hudek and Brown, Methods, PDF pp. 9 and 12](https://doi.org/10.1186/1471-2105-6-273)
- **Primary readout.** Pool the no-added-edits, moderate, and stress conditions and the low-, middle-, and high-confidence groups. State this pooling explicitly when presenting the overall and per-span results. For each pooled summary, divide the total recovered queries by the total queries in the pool, so each query contributes equally. Report top-1 and top-5 recovery and paired differences in percentage points, overall and at each of the five source spans. Report aligned-pair precision and recall for the top reported alignments with the number of queries contributing to those summaries. Give completion alongside recovery.
- **Signal retained by the MAP sequence.** For low-confidence stress queries at 5,000 and 10,000 bases, compare the simulated query with the MAP sequence at the true paired coordinates. Count overlapping exact 11-mers whose pairs are contiguous in both sequences before masking. Median MAP identity was 82.7% and 82.6%, and median exact-word counts were 542 and 1,042.5, respectively. Median aligned-pair recall of the top BLAST hit was 96.9% and 97.4%. These queries retained strong signal for both seeding and gapped alignment. As a check for oversized reported intervals, require that the overlap also cover at least 75% of the reported reference interval. All top-1 and top-5 recovery counts stayed the same on both panels. [MAP signal audit](../results/v2/benchmark/map-signal.json)

### Effect of source confidence and edit level

- **Inputs.** Follow the pooled summary with a breakdown of the Probalign and MAP-reference BLAST results from the same runs. Use the reported hits at the same frozen cutoffs. Group the results by source span, mean source-confidence group, and edit condition.
- **Confidence.** At each span and edit condition, show the paired recovery difference in the low-, middle-, and high-confidence groups. Use these differences to assess whether the benefit is larger in low-confidence regions. State the number of queries and distinct source blocks in each group, and refer to the confidence summaries in Evaluation for the actual ranges sampled at each length.
- **Edits and span.** Compare how the recovery difference between Probalign and MAP-reference BLAST changes from no added edits through moderate and stress, using the same source loci at a given span and confidence level. Interpret moderate and stress as combined substitution and indel conditions. Show results by span, including the 5,000- and 10,000-base groups.

### Contribution of weighted seeds

- **Test.** Use the full held-out positive panel. Reuse the weighted-seed Probalign runs from the end-to-end comparison and compare them with searches using called-reference 11-mers. Share the probabilistic emissions, gapped and ungapped extension rules, Forward ranking, and candidate-generation limits. Use the reporting cutoff calibrated for each seeding policy.
- **Seed availability by source confidence.** The confidence group uses the arithmetic mean of called-base confidence over the entire source span. The seed cutoff applies separately to each 11-base window and each spelling. For each sampled source interval, count the fraction of its fully contained 11-mer starts with no indexed word and the fraction with at least one indexed alternate spelling. Summarize those fractions by span length and confidence group, counting each sampled locus once across edit conditions. These quantities describe the index before the query is generated.
- **Development example.** Across all eligible 500-base development spans, the mean fraction of 11-mer starts with no indexed word is 8.63% in the low-confidence group, 1.60% in the middle group, and 0.27% in the high group. The corresponding fractions admitting an alternate spelling are 56.92%, 60.72%, and 45.96%. Each eligible span receives equal weight in this example. Use the sampled-locus summaries when interpreting benchmark outcomes.
- **Readout.** Report the fraction of queries with a true seed, a true anchor, and a recovered top-1 or top-5 hit. Compare those stages at the same source span, confidence group, and edit condition. The no-added-edits condition shows how often weighted seeds help when the query is sampled from uncertain reference bases before any edits are applied. Moderate and stress show how the difference changes as edits disrupt contiguous words. Interpret this comparison as the combined effect of admitting alternate words and losing some called-word starts. Use true-anchor and final recovery counts to see whether a difference at seeding persists through extension and ranking. Include seed-hit counts and extension work alongside recovery.

### Contribution of Forward ranking

- **Search comparison.** Use the shared endpoint groups and their representative tracebacks from §2.4 on the full held-out positive panel. Rank them by Forward and by the anchored Viterbi path score. Use the separately calibrated cutoff for each ranking. Report the change in top-1 and top-5 recovery by span, confidence group, and edit condition, with the corresponding false-hit rates. Before reporting cutoffs, count how often changing ranker moves a candidate covering at least 75% of the source locus into or out of first place. After the cutoffs, report the corresponding change in reported recovery.
- **Observed outcome.** Both weighted-seed rankers recovered 559 of 792 at rank 1 and at rank 5. Switching scores moved zero true loci into or out of first place before the reporting cutoff. Called seeds with Forward recovered 563. All four top-1 disagreements with weighted seeding were capped weighted searches that the called-seed search completed and recovered. This compares the implemented seeding and ranking choices within their work limits. [Benchmark results](../results/v2/benchmark/README.md)

### Search work and completion

For the main searches, show how time, completion, and stop reasons change with source span. Separate index or database preparation from search time. Use seed hits, ungapped pairs, gapped DP cells, distinct candidates, and Forward cells to explain where work grows. Show differences by confidence group or edit condition where they explain the scaling pattern. On the 1,189-query tuning panel, tuned Probalign took 29.5 seconds with six workers and compiled DP kernels. BLASTn took 17.8 seconds with one thread. Interpret these as elapsed times for the two implementations. Stage cell counts are available for Probalign. [Tuning summary](../results/v2/runs/extension-tuning/summary.json)

Use the main report to show pooled recovery first, followed by the confidence, edit-level, and span breakdown. Save the full breakdown by method, span, confidence group, and edit condition with the benchmark summaries. Use the appendix for supporting breakdowns that clarify the main findings.

### Extension tuning

On the follow-up panel, top-1 recovery was 138 of 189 for the original Probalign settings, 165 for the tuned settings, and 187 for MAP-reference BLAST. Positive completion was 186, 169, and 189, respectively. The methods reported hits on 18, 14, and 2 of 1,000 completed controls. The tuned gain over the original setting was 14.3 percentage points (95% paired source-block bootstrap interval, 10.7 to 18.8). Report search work alongside these outcomes. At 5,000 bases, the tuned settings recovered five of nine stress queries, up from zero. At 10,000 bases, the tuned search hit its gapped work cap on all 16 moderate or stress queries for which it proposed a qualifying interval. The other two completed without a qualifying interval. [Tuning results](../results/v2/runs/extension-tuning/README.md)

### Tables and figures for the report

- **Main results table.** Give top-1, top-5, positive completion, and controls with any hit, with denominators. Show the original four-configuration benchmark and the three-configuration tuning comparison in separate blocks. Add paired differences in the text or table caption. [Original benchmark](../results/v2/benchmark/summary.json) · [Tuning comparison](../results/v2/runs/extension-tuning/summary.json)
- **Recovery by span and edit condition.** Plot top-1 recovery against source span on a log-length axis for weighted Probalign and MAP-reference BLAST. Use the original panel and one subplot per edit condition. Pool confidence groups within each plotted span and edit condition, label denominators, and give the confidence breakdown in the appendix or archived summary. The text should highlight the MAP signal observed within the low-confidence stress cohorts. [Original benchmark](../results/v2/benchmark/summary.json) · [MAP signal audit](../results/v2/benchmark/map-signal.json)
- **Where long stress searches fail.** Use grouped counts from the same fresh tuning panel at 5,000 and 10,000 bases. For each original and tuned configuration, show queries with a true anchor, queries with any qualifying proposed interval including provisional intervals, and queries with confirmed top-1 recovery. Each span has nine stress queries. At 5,000 bases the counts are 9, 0, 0 for the original setting and 9, 9, 5 for the tuned setting. At 10,000 bases they are 9, 0, 0 and 9, 7, 0, respectively. This distinguishes candidate coverage from completion and reporting. [Per-query results](../results/v2/runs/extension-tuning/evaluation/)
- **Appendix tables.** Use exact values for development finalists, frozen score cutoffs, span-specific work caps, and controls with hits by span. Include compact confidence and edit breakdowns and point to the archived summaries for all 45 cells per configuration. [Benchmark cutoffs](../results/v2/benchmark/frozen-hit-cutoffs.json) · [Tuning selection](../results/v2/runs/extension-tuning/frozen-selection.json)

## 5. Discussion

Answer the study questions in order. Interpret pooled recovery across the full mix of edit conditions and confidence groups alongside the separate group results and realized false-hit rates. Discuss how candidate generation limits which loci reach Forward and how Forward work changes with length. Treat elapsed time as a comparison of implementations, including Python and compiled BLAST+. Discuss simulated edits, independent reference positions, and evaluation on a single ancestral fragment.

For Forward ranking, connect the motivation from prior work to the paired recovery difference on shared candidates at comparable held-out false-hit rates. Report the size and uncertainty of the difference alongside the extra Forward work. If recovery improves, describe the conditions where the gain appears. If the evidence is inconclusive, say that the benchmark found no clear recovery advantage for this reference fragment under the tested conditions. Use the uncertainty interval to distinguish a small measured effect from limited precision. [Durbin et al., §4.5](https://doi.org/10.1017/CBO9780511790492.005) · [Eddy, 2008](https://doi.org/10.1371/journal.pcbi.1000069)

**Interpret the long-query failure in the order of the search stages.** In the original run, both seeding policies found true seeds and anchors on all 84 stress queries at 5,000 and 10,000 bases. Both searches completed, but the weighted rankers had zero qualifying top-five intervals even before score cutoffs. In the tuned run, wider extension often proposed qualifying intervals and the gapped work cap became the limiting stage at 10,000 bases. The MAP reference retained enough exact seed opportunities and paired-base signal for BLAST in these cohorts. This is evidence about the supplied fragment and simulator. The overall comparison combines candidate generation, extension, and scoring. Local search can also legitimately return a short related segment, while our benchmark rewards recovery of most of a fragment simulated from one locus. [Original benchmark](../results/v2/benchmark/README.md) · [MAP signal audit](../results/v2/benchmark/map-signal.json) · [Tuning results](../results/v2/runs/extension-tuning/README.md)

**V1 context if the report mentions earlier rates.** V1 tested 50-, 100-, and 200-base source spans and counted a hit with at least 50% of true aligned pairs. Its weighted search recovered 507 of 540 at rank 1 under that rule. Rescoring those saved hits under the V2 source-interval rule gives 479 of 540. On the 100-base cohort and the common V2 rule, V1 recovered 163 of 180 and the original V2 run recovered 158 of 180. The runs used different query samples. Use the V2 within-panel comparisons for any paired claims. [V1 plan](v1-plan.md) · [V1 archived hits and truth](../results/v1/benchmark/) · [V2 benchmark](../results/v2/benchmark/README.md)

### Limitations and future work

- **Search settings.** Interpret the fixed-setting benchmark alongside the extension tuning results. Discuss how loosening gapped pruning changes the ability to cross stretches of edits and how extra work can offset recoveries under a fixed cap. The tuning experiment uses the 11-mer index and fixed seed cutoff $\rho=0.75$ throughout.
- **Transition estimates from homologous sequences.** The benchmark uses hand-chosen profile HMM transition probabilities that favor infrequent, short gaps. Future work could collect real homologous query sequences with independently supported reference loci and use Baum–Welch to estimate gap-opening and gap-extension probabilities while treating the exact alignment paths as unknown. See [the transition assumptions in §2.2](#22-alignment-and-background-models).
- **Additional experiments.** A controlled comparison with the same weighted seeds could isolate the effect of probabilistic emissions on locus recovery. Select examples for the report based on the benchmark findings and keep the full list in [V2 optional follow-ups](v2-optional-follow-ups.md).
- **Reducing search work.** Discuss three ideas for future work. Consolidating overlapping anchors before gapped extension could reduce repeat extension. BLASTn tracks explored positions on each diagonal during ungapped extension, which is a precedent for avoiding redundant work. A permissive Viterbi score filter could reduce downstream Forward work, as in HMMER3 and nhmmer. Chaining collinear anchors could link evidence across noisy stretches and guide banded extension for long queries, as in minimap2. The intervening sequence still has to support the join. Any later test should measure lost true loci, completion, and work saved at each stage. [NCBI nucleotide extension implementation](https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/na__ungapped_8c_source.html) · [Eddy, 2011, Fig. 4](https://doi.org/10.1371/journal.pcbi.1002195.g004) · [Wheeler and Eddy, 2013, §2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3777106/) · [Li, 2018, §§2.1–2.2](https://doi.org/10.1093/bioinformatics/bty191)

## References

List works cited in the main report and appendix. Record the section, page, equation, or figure that supports each claim in the [citation guide](../report/citation-guide.md).

## Appendix — Reproducibility details

- **Benchmark inputs.** Document simulator parameters, random seeds, source-block assignments, confidence boundaries, and the exact recovery rule. Give counts, source-block counts, medians, and quartiles for the eligible and sampled spans by length, split, and confidence group. Point to the saved query and truth manifests.
- **Search and calibration.** Document the seed and extension settings, background model, and method-specific cutoffs. For each cutoff, give the held-out control counts by method and span: completed searches, searches with hits, and total distinct reported hits. Give the final candidate-generation caps by span, how each kind of work is counted, how development runs informed the limits, and what happens when a search reaches one. Document the recorded stop reasons and how provisional hits are handled. Save the configuration, cutoffs, per-query results, and summary with the benchmark outputs.
- **BLAST+ baseline.** Document MAP FASTA preparation, installation source and version, exact commands, runtime environment, and thread count. Refer to the appendix from the Evaluation section.

### Extension parameter selection

Keep the 11-mer index, profile HMM, original span-specific work caps, and locus recovery rule fixed. On 90 development positives, two loci from each span and confidence group with all three edit conditions, screen settings by the number of completed searches that propose any interval covering at least 75% of the source. Use completion, fewer gapped DP cells, and then the original setting to break ties. Start with $X_g\in\{16,24,32\}$ bits. At the better wider drop, test $T_u\in\{12,16,20,24,28,32\}$ bits, then check all three gapped drops again with the chosen trigger. Compare $X_u\in\{8,12,16\}$ bits using the best screened gapped settings. Record the work and the coverage of provisional candidates from capped searches.

Confirm the original setting and the two best alternatives using Forward on the same 117 development positives and 500 length-matched background controls. Fit each reporting cutoff to the 1% development false-hit target. Select by top-1 locus recovery, then positive completion, then fewer gapped and Forward cells, and keep the original setting on an exact tie. Freeze settings and score cutoffs before evaluating the original and selected settings and MAP-reference BLAST on the fresh positive and background-control panel. Retain the original development and held-out blocks and use a new sampling seed. Exclude exact starts previously used for each held-out span. Different starts in a block can overlap. Report five fresh held-out loci per confidence group through 1,000 bases and three at 5,000 and 10,000 bases. Each locus supplies all three edit conditions. Use 200 background controls per span.

### Exploratory extension checks

Two single-anchor checks on the original low-confidence stress queries used one true anchor near the query midpoint for each of 5,000 and 10,000 bases. At $X_g=16$ bits the proposed intervals covered 8.8% and 2.8% of their respective source spans. At $X_g=32$ both covered 100%, with about 20 and 74 times as many gapped DP cells. These checks illustrate a mechanism on individual queries.

After tuning, two capped 10,000-base queries from the fresh panel were replayed at a 32-million-cell gapped cap with the frozen settings and reporting cutoff. The low-confidence moderate and stress queries both completed with a qualifying top hit, visiting 16.8 and 31.4 million gapped cells, respectively. Use these replays to illustrate cap effects. Estimate held-out recovery and false hits from the frozen full-panel searches.

### Weighted index construction

Given the reference distributions $P$, configured lengths $W$, and build cutoffs $\tau_w$ (normally $\rho_{\mathrm{build}}^w$), return a dictionary from DNA strings to lists of reference starts and log probabilities. Write $\ell_i(b)=\log_2 P_i(b)$ and $m_i=\max_b\ell_i(b)$, with $\log_2 0=-\infty$. For a start $j$ and a length $w$ that fits in the reference, let $U_j(w)=\sum_{k=0}^{w-1}m_{j+k}$ be the log probability of its most probable word and $c_j(w)=\log_2\tau_w-U_j(w)$ the minimum allowed log-probability difference from that word. Set $c_j(w)=+\infty$ for unconfigured lengths or windows that run off the reference. Precompute $T_j(d)=\min_{w\in W,\,w\ge d}c_j(w)$ from longest to shortest, with the empty minimum equal to $+\infty$.

```text
index ← empty dictionary of posting lists
for each reference start j:
    visit(j, empty string, 0)
return index

visit(j, prefix, delta):
    d ← length(prefix)
    if delta < T_j(d):
        return
    if d is in W and delta ≥ c_j(d):
        append (j, U_j(d) + delta) to index[prefix]
    if delta < T_j(d + 1):
        return
    for b in {A, C, G, T}:
        visit(j, prefix + b, delta + ℓ_(j+d)(b) − m_(j+d))
```

Here $\delta\le 0$ is the prefix log probability minus the log probability of the most probable prefix of the same length. Future base choices can only decrease $\delta$ or leave it unchanged. The minimum in $T_j(d)$ keeps a branch whenever at least one remaining length could qualify, even if the prefix fails the cutoff at its current length.

### BLAST baseline commands

Run local NCBI BLAST+ with the nucleotide `blastn` task, the `-strand plus` query setting, and one thread. Use the reported strand and coordinates to verify that hits are in the supplied query and reference orientations. Exclude any opposite-orientation hit before calibration, ranking, or evaluation. Convert BTOP traceback operations into the shared coordinate, CIGAR, and overlap policy. The `-evalue 10000` search ceiling collects candidate hits. Calibrate the reporting cutoff on BLAST bit score. Record the version and exact commands in the benchmark artifacts. [NCBI BLAST+ options](https://www.ncbi.nlm.nih.gov/sites/books/NBK279684/)

```sh
makeblastdb -in reference-map.fa -out reference-map -dbtype nucl -blastdb_version 4
blastn -task blastn -db reference-map -query test.fa -strand plus \
  -evalue 10000 -num_threads 1 \
  -outfmt '6 qseqid qstart qend sstart send sstrand bitscore evalue btop' -out test.tsv
```

### Verification before the V2 benchmark

- Check input normalization, emissions at $\epsilon=0$ and $0.02$, exact scores against enumerated paths, impossible emissions, and traceback rescoring. Use exhaustive weighted-index checks for alternate spellings, cutoff equality, and qualifying longer words.
- Check anchored Viterbi with X-drop disabled against paths through the same anchor, then use a gapped example that is recovered under a loose drop limit and pruned at a tighter one. Cover repeated loci, gap CIGARs, no-hit queries, and resource-limit status. Verify that the search and the BLAST baseline score an asymmetric forward match and do not report the same locus for its reverse complement.
- Verify fixed-endpoint Forward against enumerated paths and exact Viterbi on the same path set. Check rolling rows against the dense recurrence. Check that two anchors with identical endpoints and different CIGARs produce one candidate, one Forward calculation, and the same representative traceback under both rankings, regardless of anchor order. Include a ranking reversal in which the candidate with the weaker best path survives the Forward reporting cutoff.

## Completed experiment checks and run record

- [x] Confirm the primary Forward ranking design, background convention, and controlled comparison.
- [x] Check completion and confirm panel sizes and candidate generation caps through 10,000-base source spans on development data.
- [x] Review completion and false-hit rates by span on development data.
- [x] Verify Forward ranking on short spans.
- [x] Freeze the benchmark protocol and cutoffs before held-out evaluation.
- [x] Verify the frozen cutoffs on held-out controls and record the run used for the V2 report.

As each item is resolved, record the date, decision, and supporting run or discussion in the relevant section.

**2026-12-10 benchmark.** The implementation verified both ranking paths on short searches. The development feasibility pilot froze the panel sizes and span-specific work caps before held-out evaluation. The run retained all five spans with 20 held-out loci per confidence group through 5,000 bases and 8 at 10,000 bases. Each locus supplied three edit conditions. Development controls set the score cutoffs before the held-out searches, where we measured recovery, completion and realized false-hit rates. [Frozen design](../results/v2/benchmark/frozen-design.json) · [Frozen cutoffs](../results/v2/benchmark/frozen-hit-cutoffs.json) · [Benchmark results](../results/v2/benchmark/README.md)

**2026-12-10 extension tuning.** Froze the selected parameters and reporting cutoffs after development confirmation, then completed the paired held-out comparison. The appendix records how the parameters were chosen. The Results section reports the recovery gain and the work-cap failures. [Tuning protocol](../results/v2/runs/extension-tuning/protocol.json) · [Frozen selection and cutoffs](../results/v2/runs/extension-tuning/frozen-selection.json) · [Tuning results](../results/v2/runs/extension-tuning/README.md)
