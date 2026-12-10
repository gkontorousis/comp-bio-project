# Hamada, Wijaya, Frith, and Asai (2011)

**Probabilistic alignments with quality scores: an application to short-read mapping toward accurate SNP/indel detection.** *Bioinformatics* 27(22), 3085–3092. Page numbers below follow the journal pagination. [Article](https://doi.org/10.1093/bioinformatics/btr537) · [Local PDF](<../Hamada 2011 - Probabilistic alignments with quality scores- an application to short-read mapping toward accurate SNP_indel detection.pdf>)

## Main contribution

The paper uses the probabilities of alternative alignments to improve which base pairs and gaps are reported when mapping short reads. Sequencing quality scores provide uncertainty about the bases in the **read**. The method carries that information into a distribution over alignments, then uses the distribution to choose an alignment for downstream variant calling. [Introduction and §§2.1–2.4, pp. 3085–3087](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=2)

## How LAST finds and refines a candidate

1. Find seeds and extend each seed without gaps.
2. Select a gapless core consisting of a run of identical matches. Extend with gaps from both ends of the core. The gapped dynamic program seeks a high-scoring path and uses X-drop to limit the region it explores. This plays the same role as our anchored Viterbi stage. LAST extends from the ends of a core using substitution and gap scores. Probalign extends from a single paired anchor using profile HMM log-odds.
3. Run Forward–Backward in the cells explored by gapped X-drop, with the core kept fixed. Use the resulting marginal probabilities in a separate dynamic program that chooses the reported base pairs and gaps.

[Hamada et al., §2.6, p. 3087](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=3) · [Kiełbasa et al., Supplement §1.4.2](https://genome.cshlp.org/content/suppl/2011/01/06/gr.113985.110.DC1/kielbasa-som.pdf#page=10)

## Why Forward–Backward can change the reported alignment

Equation 1 averages substitution likelihood ratios over plausible true read bases before taking the logarithm, following Frith et al. (2010). Equation 2 then gives an alignment $A$ weight $\exp(S(A)/T)$, where $S(A)$ is its quality-aware alignment score and $T$ is the score scale. Normalizing by the sum of weights over allowed alignments gives $p(A\mid x,y)$. The maximum-score path also has the highest individual probability. Forward–Backward sums the probability across paths that contain a particular pairing, or that place a given base in an internal gap or an unaligned flank. [Hamada et al., §§2.1–2.3, p. 3086](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=2) · [Frith et al. (2010) notes](frith-2010.md)

For example, the best path might carry 40% of the probability and pair query base 12 with reference base 20. Two other paths carrying 35% and 25% might both pair query base 12 with reference base 21. The latter pairing then has 60% support across the three paths. A decoder uses that support while enforcing that the full set of reported pairings forms a valid alignment.

- **$\gamma$-centroid decoding** scores pairing $x_i$ with $y_k$ by $(\gamma+1)p_{ik}-1$, where $p_{ik}$ is the marginal probability of the pair. Increasing $\gamma$ makes the decoder accept weaker pairings, trading precision for recall. [§2.4.1, Eqs. 3–4, p. 3086](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=2)
- **LAMA decoding** also uses explicit marginal probabilities for internal gaps and unaligned flanks. This gives it a direct basis for deciding whether to report a gap. [§2.4.2, Eqs. 5–6, p. 3087](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=3)

## Mapping locations and measuring accuracy

For a read with several candidate locations, the 2011 mis-mapping probability in Eq. 7 normalizes the exponentiated **original best-alignment scores** across those locations. The Forward–Backward decoder then addresses the base pairings and gaps within an alignment. Later LAST experiments explicitly used Forward scores to choose among candidates, summing alignment probabilities within the X-drop region. [Hamada et al., 2011, §§2.5–2.6, p. 3087](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=3) · [Hamada et al., 2017, Table 1 and accompanying text](https://doi.org/10.1093/bioinformatics/btw742)

- **Benchmark.** The simulated mapping datasets used 76-base reads from human chromosome 1 with known origins, substitutions and indels, and simulated sequencing errors based on real quality strings. A mapping counted as correct if it shared at least one ungapped column with the true alignment. Aligned-column accuracy required an exact base pairing, while gap accuracy allowed a gap position to shift by up to three bases. The paper reports sensitivity and positive predictive value (precision) for each measure. [§§3.1.1–3.1.2, p. 3087](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=3)
- **Results.** The authors summarize gains of about 2% in aligned-column sensitivity and 6% in gap sensitivity at similar precision, compared with the original max-score alignment. Figure 2 shows one dataset and the trade-off as $\gamma$ changes. Small $\gamma$ values can hurt gap precision for the $\gamma$-centroid decoder. [§§3.2.2–3.2.3 and Fig. 2, pp. 3088–3089](https://academic.oup.com/bioinformatics/article-pdf/27/22/3085/48861498/bioinformatics_27_22_3085.pdf#page=5)

## What this means for Probalign

- **Finding the locus.** Probalign uses uncertainty about ancestral *reference* bases in both weighted seed lookup and profile HMM emissions. The current design uses anchored Viterbi to propose query and reference endpoints. Forward sums all allowed paths between those endpoints, including paths that bypass the anchor, and supplies the score for ranking candidate loci. [V2 plan, §§2.1–2.4](../../docs/v2-plan.md#21-local-alignment-to-a-reference-profile)
- **Choosing the alignment.** The current design reports the anchored Viterbi traceback. A separate benchmark could hold the Forward-selected intervals fixed and compare exact Viterbi with an alignment decoded from Forward–Backward marginals over the same allowed paths. Pair precision and recall against simulation truth would isolate the effect of decoding. Keeping the intervals fixed also keeps the locus ranking fixed during this comparison. [V2 optional follow-ups](../../docs/v2-optional-follow-ups.md#forward-computation-and-alignment-output)
