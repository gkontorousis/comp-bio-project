# Probabilistic genome data (COMP 561 – option 2)

Source: https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome.html

## Files

| File | Description | Size |
|------|-------------|------|
| `chr22.maf.ancestors.42000000.complete.boreo.fa` | Predicted BoreoEutherian ancestor sequence (portion of chr22). Raw sequence, no FASTA header. | 604,466 bytes (~590 KB) |
| `chr22.maf.ancestors.42000000.complete.boreo.conf` | Per-position confidence values (space-separated). | 3,022,330 bytes (~2.9 MB) |

**Total on disk:** ~3.5 MB (3,626,796 bytes).  
**Sequence length:** 604,466 nt (one confidence value per position).

## Confidence model

Each position has a confidence \(c \in [0, 1]\): the probability that the predicted nucleotide in the `.fa` file is correct.

If the prediction is incorrect (probability \(1 - c\)), that remaining mass is split equally across the other three nucleotides: each gets \((1 - c) / 3\).

For predicted base \(b\) with confidence \(c\):

| Nucleotide | Probability |
|------------|-------------|
| Predicted \(b\) | \(c\) |
| Each of the other 3 | \((1 - c) / 3\) |
