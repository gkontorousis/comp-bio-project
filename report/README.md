# Probalign v2 report draft

The draft evaluates Probalign with its selected extension thresholds against MAP-reference BLAST. The appendix describes how the thresholds were chosen. The main report budget is 5–6 pages including references, followed by a 1–2 page appendix. Results and author details are still in draft. [Experiment archive](../results/v2/runs/extension-tuning/README.md)

- [V2 plan and report structure](../docs/v2-plan.md)
- [Citation guide](citation-guide.md)

## Build

The draft uses the official OUP LaTeX class linked from the [ISMB/ECCB Proceedings guidelines](https://www.iscb.org/ismbeccb2027/call-for-submissions/proceedings), with the large, modern, two-column layout. The headers identify it as a course research draft. The class and bibliography style are distributed in the [OUP template package](https://ctan.org/pkg/oup-authoring-template). This draft was built with version 1.5.

With the OUP package, PGF/TikZ, PGFPlots, and latexmk installed, run from the repository root

```sh
mkdir -p cache/report-v2/build
cd report
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=../cache/report-v2/build main.tex
cp ../cache/report-v2/build/main.pdf report.pdf
```

The local build can also use the unpacked OUP template in `cache/report-v2/oup-authoring-template` by prepending that directory to `TEXINPUTS` and `BSTINPUTS`. On the current checkout, the extra TeX packages used for the draft are in `cache/report-v2/texmf`, which can be set as `TEXMFHOME` for this build.
