# Probabilistic genome data

Download the boreoeutherian reference sequence and per-base confidence files listed below from the McGill COMP 561 dataset page. If the downloads are compressed, extract them. Place both files directly in the repository's `data/` directory with the exact filenames below so `configs/pilot.json` can find them. [McGill course dataset](https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome.html)

- [Download the reference sequence (.fa)](https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome/chr22.maf.ancestors.42000000.complete.boreo.fa)
- [Download the confidence values (.conf)](https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome/chr22.maf.ancestors.42000000.complete.boreo.conf)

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
