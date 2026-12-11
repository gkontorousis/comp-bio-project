#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../report"
cache_dir="$PWD/../cache/report-v2"
build_dir="$cache_dir/build"
mkdir -p "$build_dir"

TEXINPUTS="$cache_dir/oup-authoring-template:${TEXINPUTS:-}" \
BSTINPUTS="$cache_dir/oup-authoring-template:${BSTINPUTS:-}" \
TEXMFHOME="$cache_dir/texmf" \
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir="$build_dir" main.tex

cp "$build_dir/main.pdf" report.pdf
printf 'Built %s/report.pdf\n' "$PWD"
if ! open report.pdf 2>/dev/null; then
  printf 'Could not launch a PDF viewer. Open report.pdf from the report folder.\n' >&2
fi
