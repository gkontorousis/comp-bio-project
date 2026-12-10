# Durbin, Eddy, Krogh, and Mitchison (1998)

**Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids.** Cambridge University Press. The notes use printed page numbers. Add ten for the corresponding page in the local PDF. [Local PDF](<../Durbin 1998 - biological-sequence-analysis.pdf>) · [Chapter 4](https://www.cambridge.org/core/books/abs/biological-sequence-analysis/pairwise-alignment-using-hmms/9842FD5CF12FAA2A1EFC6331BC94E8FB) · [Chapter 5](https://www.cambridge.org/core/books/biological-sequence-analysis/profile-hmms-for-sequence-families/DD9D3F919C3C75ED6504BE90918D4A54)

## Which background belongs in the denominator?

**§2.2, pp. 14–15, Equations 2.1–2.3.** “Given a pair of aligned sequences” means two equal-length sequences are supplied with a known, ungapped column pairing. The match model assigns a joint probability to each column. The random model assigns independent background probabilities to the letters of both sequences at their given lengths. It is equivalent to running the same single-sequence background twice, independently. Taking the logarithm turns the whole-alignment ratio into a sum of column scores.

![An aligned column is scored as the log of its joint probability over the product of the two background frequencies. The full alignment score sums the column scores.](equations/durbin-1998/given-alignment.svg)

<!-- equation: given-alignment
\begin{aligned}
P(x,y\mid M) &= \prod_{i=1}^{n} p(x_i,y_i) \\[4pt]
P(x,y\mid R) &= P(x\mid R)P(y\mid R) \\
             &= \left(\prod_{i=1}^{n}q(x_i)\right)\left(\prod_{j=1}^{n}q(y_j)\right) \\[4pt]
S(x,y) &= \log\frac{P(x,y\mid M)}{P(x,y\mid R)} = \sum_{i=1}^{n}s(x_i,y_i) \\
s(a,b) &= \log\frac{p(a,b)}{q(a)q(b)}
\end{aligned}
-->

**§4.1, pp. 83–86, Equation 4.2 and Figure 4.3.** The random pair HMM generates the first sequence in state `X` and the second in state `Y`. The strings are independent and each has its own geometric length distribution, including length zero. The alignment pair HMM assigns a likelihood to a path by multiplying its emissions and transitions, including termination. Durbin’s local model adds background states for unaligned flanks, whose contributions mostly cancel in the ratio.

![The random pair HMM multiplies the independent likelihoods of the two sequences, including a geometric length factor for each.](equations/durbin-1998/random-pair-hmm.svg)

<!-- equation: random-pair-hmm
\begin{aligned}
P(x,y\mid R) &= \left[\eta(1-\eta)^n \prod_{i=1}^{n}q(x_i)\right]
                 \left[\eta(1-\eta)^m \prod_{j=1}^{m}q(y_j)\right] \\[4pt]
             &= \eta^2(1-\eta)^{n+m}\prod_{i=1}^{n}q(x_i)\prod_{j=1}^{m}q(y_j)
\end{aligned}
-->

**§5.4, pp. 109–111.** In profile search, both hypotheses explain one observed sequence given a fixed profile. Durbin’s displayed null is the product of background frequencies at the observed length. He divides both the Viterbi and Forward likelihoods by this same background and illustrates Forward database search with globins. Equation 5.1 shows how to compute the whole score by adding position-specific emission log-odds and transition terms.

![The fixed-profile null multiplies the background frequencies of the residues in the one observed sequence.](equations/durbin-1998/profile-background.svg)

<!-- equation: profile-background
P(x\mid R)=\prod_{i=1}^{n}q(x_i)
-->

### When the reference factor cancels

A two-sequence likelihood ratio reduces to a one-sequence ratio when both models give the part held fixed the same marginal probability. That common factor cancels.

![The column ratio factors into the marginal ratio for a times the conditional ratio for b given a. The first factor is one if both models give a the same marginal probability.](equations/durbin-1998/conditional-ratio.svg)

<!-- equation: conditional-ratio
\frac{p(a,b)}{q(a)\,q(b)}
= \frac{P(a\mid M)}{q(a)}\,\frac{P(b\mid a,M)}{q(b)}
-->

The first factor is 1 when both models give `a` the same marginal probability. For example, suppose both models give `A` probability 0.25, the background gives `G` probability 0.25, and the match model gives `G` probability 0.10 given `A`. The `A` factor cancels and the two ratios agree.

![The joint ratio (0.25 × 0.10)/(0.25 × 0.25) simplifies to the conditional ratio 0.10/0.25, which is 0.4.](equations/durbin-1998/worked-example.svg)

<!-- equation: worked-example
\frac{0.25\times 0.10}{0.25\times 0.25}=\frac{0.10}{0.25}=0.4
-->

## What Viterbi, Forward, and Forward–Backward compute

Let `Lπ` be the joint likelihood of the observed sequences and path π under the alignment model, `F` the sum of those likelihoods over allowed paths, and `B` the background likelihood. Viterbi maximizes the joint likelihood and returns a traceback. Forward sums the likelihoods. Both log-odds scores use the same background. (§§4.1–4.2, pp. 82–88.)

![The path score is log base 2 of the path likelihood divided by B. Viterbi uses the maximum path likelihood, and Forward uses the sum.](equations/durbin-1998/viterbi-forward.svg)

<!-- equation: viterbi-forward
\begin{aligned}
L_\pi &= P(x,y,\pi\mid M),\qquad F=\sum_{\pi'} L_{\pi'} \\[3pt]
S_\pi &= \log_2\frac{L_\pi}{B},\quad
S_{\mathrm V}=\log_2\frac{\max_\pi L_\pi}{B},\quad
S_{\mathrm F}=\log_2\frac{F}{B}
\end{aligned}
-->

**Posterior of a complete path (§4.2, p. 88, Equation 4.3).** To get the numerator, multiply the emissions and transitions along the specified path. Viterbi supplies that likelihood for the best path. Forward supplies the denominator, so a Backward pass is unnecessary for this posterior. The background cancels when we subtract the Forward score from the path score in bits. For a path score of 18 bits and a Forward score of 20 bits, the path posterior is 0.25. Within the same interval and allowed path set, every path shares the same normalizer, so Viterbi also maximizes the whole-path posterior.

![The complete-path posterior is the path likelihood over F. In score units, it is two raised to the path score minus the Forward score.](equations/durbin-1998/path-posterior.svg)

<!-- equation: path-posterior
\begin{aligned}
P(\pi\mid x,y,M)&=\frac{L_\pi}{F}=\frac{L_\pi/B}{F/B} \\[4pt]
\log_2 P(\pi\mid x,y,M)&=S_\pi-S_{\mathrm F} \\[4pt]
P(\pi\mid x,y,M)&=2^{S_\pi-S_{\mathrm F}}
\end{aligned}
-->

**Posterior of an aligned pair (§4.4, pp. 91–95, Equation 4.4).** Forward–Backward gives the marginal probability that a particular pair of positions is aligned. The sum of these posteriors along an alignment gives its expected number of correct pairs. Durbin uses a second dynamic program to maximize that sum, which can pick a different traceback from Viterbi. Hamada et al. use related posterior-decoding objectives with quality-aware scores. Their γ-centroid method uses pair posteriors, and LAMA also uses gap posteriors. [Hamada et al., 2011, §§2.3–2.6](https://doi.org/10.1093/bioinformatics/btr537)

![The pair posterior sums the likelihood of paths containing the pair and divides by F. Expected correct pairs sum the pair posteriors along an alignment.](equations/durbin-1998/pair-posterior.svg)

<!-- equation: pair-posterior
\begin{aligned}
p_{ij}&=\frac{\displaystyle\sum_{\pi:\,(i,j)\in\pi} L_\pi}{F} \\[5pt]
\mathbb{E}[\text{correct pairs in }A\mid x,y,M]&=\sum_{(i,j)\in A}p_{ij}
\end{aligned}
-->

**Why Forward for database search (§4.5, pp. 95–98, especially PDF p. 108).** A candidate with paths of likelihood 0.05 and 0.05 has more total support than one with a single path of 0.08, even though its best path is weaker. Durbin’s Figure 4.7 makes the same point with a rare motif-producing path that contributes to the sequence likelihood without winning under Viterbi. A locus can have strong support while its exact traceback remains uncertain. Forward ranks by total support, and Viterbi supplies one alignment to report.

## What this means for our ancestral reference

**Pairwise task, profile scoring model (§§5.2–5.3, pp. 103–105).** Durbin uses position-specific gap transitions when a family multiple alignment provides evidence for where gaps occur. He also shows how a pair HMM with one sequence held fixed can be represented as a profile HMM with gap probabilities shared across positions. Our pairwise local search has that profile interpretation. The position-specific distributions describe uncertainty about one ancestral sequence. The available base calls and confidence values support varying match emissions. Estimating position-specific indel rates would require additional alignment evidence. [Ancestral data notes](../../data/README.md) · [Current gap parameters](../../src/probalign/model.py#L19)

**Base uncertainty and path uncertainty.** Our match emission averages the substitution model over possible ancestral bases at a position. This accounts for which base was present. Forward sums over which alignment path was taken. The per-match composition term divides the match emission by the query background frequency. Insertions use that same frequency, so their composition terms cancel. Deletions consume no query base. Adding local contributions and taking the whole-path log-odds ratio are equivalent calculations. [Frith 2010 overview](frith-2010.md) · [Current report](../../report/main.tex#L44)

![Our match emission averages the substitution probability over the ancestral base distribution. The match composition score is the base-2 log of the emission divided by the query background frequency.](equations/durbin-1998/project-emission.svg)

<!-- equation: project-emission
\begin{aligned}
e_M(q_i,j)&=\sum_{b\in\{\mathrm A,\mathrm C,\mathrm G,\mathrm T\}}P_j(b)E(q_i\mid b) \\[4pt]
s_{\mathrm{composition}}(q_i,j)&=\log_2\frac{e_M(q_i,j)}{f(q_i)}
\end{aligned}
-->

**Why the background includes a length term.** As in §5.4, we score the query against a fixed profile. Our null draws independent bases from `f` and uses Eddy’s geometric length distribution with continuation probability `r`. At the pilot setting of 0.99, the null generates a mean length of 99 bases. Length factors are shared across loci for the same query segment. For hits covering different lengths, the null length term alone adds about 0.0145 bits per additional query base. The net effect also depends on the alignment model’s transitions and termination. A comparison in which length contributes no evidence would condition both hypotheses on length. [Eddy, 2008](https://doi.org/10.1371/journal.pcbi.1000069) · [Frith, 2020, §§4.2 and 5.3](https://doi.org/10.1093/bioinformatics/btz576) · [Project background](../../docs/v2-plan.md#22-alignment-and-background-models)

![Our background multiplies geometric length probability by independent base frequencies. The path score is the log ratio of the alignment likelihood to that background.](equations/durbin-1998/project-score.svg)

<!-- equation: project-score
\begin{aligned}
P_{H_0}(Q) &= (1-r)r^n\prod_{i=1}^{n} f(Q_i),\qquad n=|Q| \\[4pt]
S(Q,A,j_0) &= \log_2\frac{P_{H_1}(Q,A,\mathrm{End}\mid P,j_0)}{P_{H_0}(Q)}
\end{aligned}
-->

**V2 ranking and report.** Give the full background and path-score equations in Methods, then define the Forward score actually used to rank candidates in v2. For candidate C, the path set contains all valid paths between the proposed query and reference endpoints, including paths that bypass the seed anchor. Viterbi proposes the endpoints and supplies the CIGAR. The v2 plan applies Forward scores before the final cutoff, overlap deduplication, and top-hit selection, and compares them with Viterbi ranking at comparable false-hit rates. The existing v1 `--forward` calculation runs after hit selection. It can supply the denominator for a retained traceback’s posterior, conditional on its endpoints. Exact fixed-endpoint Viterbi can check whether that traceback is optimal over the same path set. [V2 plan](../../docs/v2-plan.md#24-forward-ranking-of-candidate-intervals) · [V1 search implementation](../../src/probalign/search.py#L128)

![The v2 candidate score is the base-2 log of the alignment likelihood summed over paths at fixed endpoints divided by the query background.](equations/durbin-1998/project-forward.svg)

<!-- equation: project-forward
S_{\mathrm F}(C)=\log_2
\frac{\displaystyle\sum_{A\in\mathcal A(C)} P_{H_1}(q,A,\mathrm{End}\mid P,j_0)}{P_{H_0}(q)}
-->
