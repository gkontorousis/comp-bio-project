# Probabilistic genome local alignment

Probalign searches a short DNA query against a probabilistic reference. It looks up weighted seed words, extends them without gaps using X-drop, then applies seed-anchored pair-HMM Viterbi alignment. The CLI reports strand, coordinates, score, CIGAR, and the work performed for every query.

The [implementation plan](docs/implementation-plan.md) describes the scoring model, seed index, experiments, and literature. The [dataset notes](data/README.md) identify the reference and confidence files used in the course project. The [research report](report/report.pdf) documents the benchmark.

## Run the search

Use Python 3.9 or newer with NumPy. Either install the package with `python -m pip install -e .` or set `PYTHONPATH=src` when running the commands below from the repository root. Configuration paths in JSON are relative to that JSON file.

~~~bash
python -m probalign index --config configs/pilot.json
python -m probalign search --config configs/pilot.json \
  --queries queries.fa --output cache/hits.jsonl --tsv cache/hits.tsv
~~~

The input reference can be a raw DNA sequence or a single FASTA record. It needs one confidence value per base. Query FASTA files can contain multiple unique IDs. Use A, C, G, and T. The index builds automatically if it is absent. The search checks both orientations against the forward reference.

The pilot builds an 11-mer weighted index. Configure `index.lengths` to store multiple word lengths in the same dictionary. Use `index --profile` to estimate build sizes before requesting a larger index. Search with `--word-length` and `--rho` to select a built length and an equal or stricter cutoff. `--seed-mode conventional` indexes the called sequence. `--scoring map` collapses the reference to its most probable base for scoring. These options are independent. The pilot settings in JSON are starting values. The benchmark records its selected settings separately.

Output coordinates are zero-based and half-open. Query coordinates always refer to the submitted sequence. CIGAR traverses the forward reference and the oriented query. `M` includes both identities and substitutions. `I` consumes only query bases and `D` consumes only reference bases. Identity against the called reference uses all alignment columns as its denominator. `--aligned-strings` includes the traceback strings. `--forward` adds a fixed-interval Forward score to the reported hits.

Each query has one JSONL record. A completed search can have an empty hit list. An incomplete search has a stop reason and may have provisional hits. At most five distinct hits are reported by default.

## Verify and benchmark

~~~bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
python -m probalign benchmark --config configs/pilot.json --output cache/benchmark
~~~

The benchmark writes positive and negative queries, truth mappings, development and held-out search results, per-query metrics, and a summary. Its search-setting sweep uses development data only. The main benchmark uses the independent fixed-span simulator. The HMM-matched queries and the exact source-span comparisons are diagnostics. Use `--quick` for a smaller smoke run.

For the MAP-reference BLAST baseline, place NCBI BLAST+ on `PATH` or pass `--blast-bin /path/to/blast/bin`. The benchmark calls BLAST locally and records its version. Set `--skip-blast` to run only the in-house methods.

To run the workflow in separate steps:

~~~bash
python -m probalign simulate --config configs/pilot.json --output cache/queries
python -m probalign search --config configs/pilot.json \
  --queries cache/queries/test.fa --output cache/hits.jsonl
python -m probalign evaluate --truth cache/queries/test.truth.jsonl --hits cache/hits.jsonl
~~~

The published results snapshot is [results/benchmark-summary.json](results/benchmark-summary.json). Rebuild the editable LaTeX report with:

~~~bash
python3 report/build_report.py
~~~
