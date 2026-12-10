# Frith, Wan, and Horton (2010)

**Incorporating sequence quality data into alignment improves DNA read mapping.** *Nucleic Acids Research*, 38(7), e100. [DOI](https://doi.org/10.1093/nar/gkq010) · [Open-access article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2853142/) · [Local PDF](<../Frith 2010 - Incorporating sequence quality data into alignment improves DNA read mapping.pdf>)

## Main contribution

The authors derive a position-specific substitution score that accounts for both uncertainty in a sequencing read and genuine differences between the read's source genome and the reference. In LAST, modeling both yielded more correct mappings for a given number of false mappings, even at 0.2% simulated divergence. The transferable idea for searching a probabilistic reference is to sum over possible base identities before taking the logarithm.

## How the method works

Let `x` be the known reference base, `y` the unknown true read base, and `d` the sequencing evidence at that read position. The ordinary substitution likelihood ratio `R(x, y)` compares an aligned pair under model `A` with an independent background pair. Equations 7–12 give the quality-aware ratio `R′(x, d)` and score `S′(x, d)`. The sum runs over the four possible read bases, and `T` scales the score.

```text
R(x, y)  = P(x, y | A) / [P(x) × P(y)]
R′(x, d) = Σ over y [P(y | d) × R(x, y)]
S′(x, d) = T × ln(R′(x, d))
```

The quality data supply the weights over possible read bases. The substitution matrix supplies the evidence for each base pair, including genuine substitutions. Averaging the likelihood ratios before taking the logarithm lets a plausible base contribute even when another possibility has zero likelihood under the alignment model.

LAST precomputes four scores per read position and uses them in ungapped and gapped extension. Seed lookup precedes quality-aware scoring and requires exact matches at the seed's selected positions (Methods, pp. 3–4).

## What the experiments found

- **Simulated reads with known origins.** The authors mapped 100,000 simulated reads per experiment to human chromosome 1, using quality strings from real reads to simulate sequencing errors. The 36-base experiment tested 0.2–2% true substitution rates as shown in Figure 2. The 51-base experiment tested 1–10% (Figure 3). Across the tested conditions, the combined scorer recovered more correct mappings at comparable false-mapping counts than either quality-only or substitution-matrix-only scoring. The result also held with a different seed scheme on the 36-base reads (Figure 4).
- **Real reads mapped across species.** Of 53,748 reads confidently placed in *D. melanogaster*, LAST estimated that 35,667 (66%) mapped correctly to *D. simulans* at a score cutoff of 150 when it modeled both sequencing errors and genuine differences, with 197 false mappings. Quality-only scoring gave 26,569 correct mappings (49%) and 194 false mappings. Allowing gaps gave a small additional improvement on these 36-base reads (Figure 5 and pp. 7–8).
- **Limits of the evidence.** The simulated reads came from the reference with substitutions and sequencing errors added. The real-read correctness estimates depend on the original *D. melanogaster* placements and the UCSC whole-genome alignment used to transfer them. The paper's mapping probabilities also depend on which candidate loci the search finds (Equation 15).

## Relevance to BLAST-like search on a probabilistic reference

- **Scoring aligned bases.** Our search problem puts uncertainty on the reference side. Given a known query base `q` and a distribution `P_j(b)` over bases at ancestral reference position `j`, the analogue of Equations 11–12 is to take the log of the weighted substitution likelihood ratio. The sum runs over the four possible reference bases, and `R(b, q)` is the ratio for known bases `b` and `q`.

  ```text
  Score(q, j) = ln(Σ over b [P_j(b) × R(b, q)])
  ```

  If a position is 60% A and 40% G, a query G receives some support from the possible G–G match and some from the possible A–G substitution. The score keeps the uncertainty about the ancestral base distinct from the model of how sequences diverge.

- **Extending and ranking local hits.** LAST shows that a position-specific score can be used in both ungapped and gapped extension within a BLAST-like search. Its mapping results give us a reason to test whether keeping the full ancestral base distribution improves the ranking of true local hits at comparable false-hit rates. The study's measured gains come from uncertainty in sequencing reads, so the size of any gain on ancestral references is an empirical question for our project.
- **Discovering candidate loci.** LAST applies the probabilities once a seed has been found. If our seed lookup uses only the most probable reference bases, it can miss a locus where a query word matches a plausible alternative spelling. Extension can only score loci reached by a seed. This leaves a separate research question about whether using reference probabilities during seed lookup recovers enough additional true loci to justify the extra search work.
