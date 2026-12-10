# Probabilistic genome local alignment

Probalign searches a short DNA query against a probabilistic reference. It looks up weighted seed words, extends them without gaps using X-drop, then uses anchored profile HMM Viterbi extension to propose candidate intervals and Forward to rank them. The CLI reports strand, coordinates, score, CIGAR, and the work performed for every query.

The [V2 plan](docs/v2-plan.md) specifies the design, evaluation, and report structure. The [V2 report draft](report/README.md) contains the revised Introduction and Methods. The [V1 implementation plan](docs/v1-plan.md) and [v0.1.0 release](https://github.com/gkontorousis/comp-bio-project/releases/tag/v0.1.0) document the earlier work. The [dataset notes](data/README.md) identify the reference and confidence files.

## Run the search

Use Python 3.9 or newer with NumPy. Either install the package with `python -m pip install -e .` or set `PYTHONPATH=src` when running the commands below from the repository root. Configuration paths in JSON are relative to that JSON file.

~~~bash
python -m probalign index --config configs/pilot.json
python -m probalign search --config configs/pilot.json --queries queries.fa
~~~

The input reference can be a raw DNA sequence or a single FASTA record. It needs one confidence value per base. Query FASTA files can contain multiple unique IDs. Use A, C, G, and T. The index builds automatically if it is absent. The search compares the supplied query orientation with the supplied reference orientation.

The pilot builds an 11-mer weighted index. Configure `index.lengths` to store multiple word lengths in the same dictionary. Use `index --profile` to estimate build sizes before requesting a larger index. Search with `--word-length` and `--rho` to select a built length and an equal or stricter cutoff. `--seed-mode conventional` indexes the called sequence. `--scoring map` collapses the reference to its most probable base for scoring. These options are independent. The benchmark records its frozen settings separately.

Output coordinates are zero-based and half-open. Query coordinates always refer to the submitted sequence. CIGAR traverses both sequences in the supplied orientation. `M` includes both identities and substitutions. `I` consumes only query bases and `D` consumes only reference bases. Identity against the called reference uses all alignment columns as its denominator. `--aligned-strings` includes the traceback strings. Forward ranking scores each distinct pair of endpoints before filtering. Use `--rank viterbi` to rank by the representative anchored path score.

Each query has one JSONL record. A completed search can have an empty hit list. An incomplete search has a stop reason and may have provisional hits. At most five distinct hits are reported by default.

## Verify and benchmark

~~~bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
mkdir -p cache/native
c++ -O3 -std=c++17 -shared -fPIC src/probalign/_kernels.cpp -o cache/native/kernels.so
PROBALIGN_KERNELS="$PWD/cache/native/kernels.so" python -m probalign benchmark \
  --config configs/pilot.json --workers 5 \
  --blast-bin /path/to/blast/bin
~~~

The benchmark writes positive and negative queries, truth mappings, development and held-out search results, per-query metrics, and a summary. The development pilot measures long-span feasibility. Development controls calibrate the reporting cutoffs, which are saved before the held-out runs. The benchmark reports source-locus recovery at 75% interval coverage and aligned-pair accuracy from the traceback. Compiled kernels are optional and recommended for the full benchmark. Parallel workers share the reference and index on POSIX systems. Use `--quick` for a smaller smoke run.

For the MAP-reference BLAST baseline, place NCBI BLAST+ on `PATH` or pass `--blast-bin /path/to/blast/bin`. The benchmark calls BLAST locally and records its version. Set `--skip-blast` to run only the in-house methods.

To run the workflow in separate steps:

~~~bash
python -m probalign simulate --config configs/pilot.json --output results/v2/runs/example/queries
python -m probalign search --config configs/pilot.json \
  --queries results/v2/runs/example/queries/test.fa --output results/v2/runs/example/hits.jsonl
python -m probalign evaluate --truth results/v2/runs/example/queries/test.truth.jsonl \
  --hits results/v2/runs/example/hits.jsonl
~~~

Probalign 0.2.0 uses the V2 experiment protocol. With no `--output`, `benchmark`, `simulate`, and `search` each save their output to a new timestamped directory under `results/v2/runs/` and print the output path. Pass `--output` to choose a specific location. Use `probalign --version` to check the software version.

The archived runs live under `results/v1/` and `results/v2/`. Saved provenance retains the original execution paths. [V1 benchmark artifacts](results/v1/benchmark/) · [V1 published summary](results/v1/benchmark-summary.json) · [V2 benchmark results](results/v2/benchmark/README.md) · [V2 report build instructions](report/README.md#build)
