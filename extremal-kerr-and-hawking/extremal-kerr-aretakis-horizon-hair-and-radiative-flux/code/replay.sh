#!/usr/bin/env bash
# Run from the extracted verification directory. Every job uses a new directory.
set -euo pipefail
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS
else shasum -a 256 -c SHA256SUMS; fi
task=${1:-integrity}
if [[ "$task" == integrity ]]; then exit 0; fi
out=${2:?provide a new directory}
root=$PWD
py=${PYTHON:-python3}
mkdir -- "$out"
if [[ "$task" == print ]]; then
 pdf=${3:?manuscript PDF required}
 tex=${4:?manuscript source required}
 pdftotext -layout "$pdf" "$out/layout"
 "$py" -B src/printcheck.py "$out/layout" "$tex" "$out/occurrences.tsv" | tee "$out/printcheck.log"
 cmp receipts/occurrences.tsv "$out/occurrences.tsv"
 exit
fi
if [[ "$task" == plots ]]; then
 cd "$out"
 "$py" -B "$root/src/figures.py" "$root/receipts/fine-reduction.log"
 for f in transport orbit bands; do
   pdflatex -halt-on-error -interaction=nonstopmode "$f.tex" > "$f.build"
   pdfimages -list "$f.pdf" > "$f.list"
   test "$(wc -l < "$f.list")" -eq 2
 done
 exit
fi
cp src/* data/* "$out/"
cd "$out"
case "$task" in
 formal)
  bash check.sh "${3:?absolute path to Mathlib package parent required}" | tee lean.log
  bash counts.sh "$3" | tee counts.log
  ;;
 reduce|test|full)
  bash reduce.sh | tee reduction.log
  if [[ "$task" != reduce ]]; then
    bash drivers.sh | tee drivers.log
    "$py" -B negative.py | tee negative.log
  fi
  if [[ "$task" == full ]]; then
    for series in base fine; do
      bash evolution.sh "$series" | tee "$series-evolution.log"
    done
  fi
  ;;
 base|fine) bash evolution.sh "$task" | tee "$task-evolution.log" ;;
 *) echo 'unknown task' >&2; exit 2 ;;
esac
