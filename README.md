# Probalign

Probalign searches DNA queries against a probabilistic reference using weighted seeds, X-drop extension, and a profile hidden Markov model. It uses anchored Viterbi extension to propose intervals and Forward scores to rank them.

## Setup

Run the commands below from the repository root on macOS or Linux. On Windows, use WSL. Install uv and sync the Python 3.12 environment from the lockfile. [Install uv](https://docs.astral.sh/uv/getting-started/installation/)

```sh
uv sync --locked --python 3.12
```

### Download the course data

Save both files directly under `data/` with their original filenames. The pilot configuration reads them from that directory. [Dataset details](data/README.md)

- [Download the reference sequence (.fa)](https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome/chr22.maf.ancestors.42000000.complete.boreo.fa)
- [Download the confidence values (.conf)](https://www.cs.mcgill.ca/~blanchem/561/probabilisticGenome/chr22.maf.ancestors.42000000.complete.boreo.conf)

To search a query FASTA directly, run `uv run --locked probalign search --config configs/pilot.json --queries queries.fa`. The pilot builds its seed index on first use.

### Set up NCBI BLAST+ 2.17.0

Download the archive for your platform. In WSL, use the Linux archive that matches `uname -m`. [BLAST+ provenance](vendor/blast/README.md)

- [Linux x86-64](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz)
- [Linux ARM64](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-aarch64-linux.tar.gz)
- [macOS universal, for Apple Silicon and Intel](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-universal-macosx.tar.gz)

Extract the archive. From the repository root, replace `/path/to/ncbi-blast-2.17.0+` with the extracted directory and run:

```sh
blast_dir='/path/to/ncbi-blast-2.17.0+'
mkdir -p vendor/blast/bin
install -m 755 "$blast_dir/bin/blastn" "$blast_dir/bin/makeblastdb" vendor/blast/bin/
vendor/blast/bin/blastn -version
vendor/blast/bin/makeblastdb -version
```

Both version commands should report `2.17.0+`.

## Reproduce the experiments

Probalign uses its Python/NumPy implementation when `PROBALIGN_KERNELS` is unset. The experiment commands work in that mode without a C++ compiler. Set `BLAST_BIN` for the NCBI baseline, then run the tests and quick benchmark before starting the full experiments.

```sh
export BLAST_BIN="$PWD/vendor/blast/bin"

uv run --locked python -m unittest discover -s tests
uv run --locked probalign benchmark --quick --config configs/pilot.json \
  --blast-bin "$BLAST_BIN" --workers 2
```

### Optional C++ acceleration

The reported benchmarks used C++17 kernels. If `c++ --version` fails, install a compiler for your platform.

- **macOS** — Run `xcode-select --install` to install Apple’s Command Line Tools. [Apple installation guide](https://developer.apple.com/documentation/xcode/installing-the-command-line-tools/)
- **Ubuntu or Debian, including WSL** — Run `sudo apt update && sudo apt install build-essential`. [Ubuntu GCC guide](https://ubuntu.com/developers/docs/howto/gcc-setup/)
- **Fedora** — Run `sudo dnf install gcc-c++`. [Fedora C++ guide](https://developer.fedoraproject.org/tech/languages/c/cpp_installation.html)

Build and enable the kernels from the repository root before running the benchmark. The Python implementation can take substantially longer, and the baseline benchmark uses pilot timings to size the long-span held-out panels. Run `unset PROBALIGN_KERNELS` to switch back to Python.

```sh
mkdir -p cache/native
c++ -O3 -std=c++17 -shared -fPIC src/probalign/_kernels.cpp -o cache/native/kernels.so
export PROBALIGN_KERNELS="$PWD/cache/native/kernels.so"
```

### Full V2 experiments

Run these commands from the same terminal. Use fresh output directories inside `results/runs/v2/reproduction/`. The baseline generates the query panels and frozen design used by tuning. The tuning run then generates the final held-out results and BLAST hits used for the component comparisons. The baseline sizes its long-query cohorts using pilot timings, so a fresh run can generate different query panels. To reproduce the report's exact panel, use the original baseline inputs as shown below.

```sh
uv run --locked probalign benchmark --config configs/pilot.json \
  --blast-bin "$BLAST_BIN" --workers 5 --output results/runs/v2/reproduction/baseline
uv run --locked python scripts/tune_v2.py --blast-bin "$BLAST_BIN" --workers 6 \
  --baseline results/runs/v2/reproduction/baseline --output results/runs/v2/reproduction/tuning
uv run --locked python scripts/compare_v2_components.py --workers 6 \
  --panels results/runs/v2/reproduction/tuning --output results/runs/v2/reproduction/components
```

`results/reports/` contains the tracked aggregates and frozen settings. The CLI writes new search, simulation, and benchmark runs under `results/runs/v2/` unless you pass `--output`. Git ignores those runs, including their query panels, BLAST output, and per-query metrics.

The pilot configuration uses `cache/indexes/` for reusable seed indexes. The optional compiled kernels go in `cache/native/`. These files can be regenerated from the inputs and source.

### Rerun the reported held-out panel

Extract the original baseline inputs from the `v2.0` tag and rerun tuning and the component comparisons. Compare recovery counts and completion statuses to the tracked summaries. Elapsed times depend on the machine.

```sh
run_dir=results/runs/v2/reproduction
original="$run_dir/v2.0"
baseline=results/v2/benchmark
mkdir -p "$original"
git archive v2.0 "$baseline/frozen-design.json" "$baseline/queries/development.fa" \
  "$baseline/queries/development.truth.jsonl" "$baseline/queries/test.truth.jsonl" | \
  tar -x -C "$original"
uv run --locked python scripts/tune_v2.py --blast-bin "$BLAST_BIN" --workers 6 \
  --baseline "$original/$baseline" --output "$run_dir/reported-tuning"
uv run --locked python scripts/compare_v2_components.py --workers 6 \
  --panels "$run_dir/reported-tuning" --output "$run_dir/reported-components"
```

## Development records

The V1 and V2 plans document how the project evolved with Codex, including the original design, later experiments, and the decisions made during review. [V1 implementation plan](docs/v1-plan.md) · [V2 experimental plan](docs/v2-plan.md) · [Report citation guide](docs/citation-guide.md)

## AI use disclosure

I used OpenAI Codex to generate and revise substantial parts of the Probalign codebase, including the search implementation and the scripts for running and evaluating benchmarks. Codex helped draft the V1 and V2 project plans and develop the experiments, including the initial simulation and evaluation protocol, the development and held-out panels, and the later threshold-tuning and component comparisons. I reviewed the generated code, experimental plans, and results in detail and iterated on the implementation and experiments before settling on the methods and analyses presented here.

I personally read and reviewed the cited research papers, checked the claims attributed to them against the original sources, and verified how the ideas adapted from those papers applied to this project. I wrote the report myself and used AI agents for suggestions on wording, clarity, and expression in selected passages. I reviewed those suggestions and made the final editorial decisions.
