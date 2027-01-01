#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
unset PYTHONPATH
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS >/dev/null
else shasum -a 256 -c SHA256SUMS >/dev/null; fi
case "${1:-all}" in
  all) for t in controls algebra numerics formal tables; do bash verify.sh "$t"; done; exit 0 ;;
  controls|algebra|numerics|formal|tables) mode=$1 ;;
  *) exit 2 ;;
esac
run=$(mktemp -d "${TMPDIR:-/tmp}/soliton.XXXXXXXX")
trap 'rm -rf -- "$run"' EXIT
cp -R src reference checks lean data logs evidence "$run/"
if [[ "$mode" == tables && -n "${2:-}" ]]; then
  pdftotext -raw "$2" "$run/extracted.txt"
fi
cd "$run"
mkdir work
cp src/*.py data/fits.txt work/
case "$mode" in
controls)
  "$py" checks/archive.py
  "$py" checks/negatives.py src
  (cd test-src/positive && "$py" sample_lean.py > Sample.lean)
  cmp test-src/positive/Sample.lean lean/Sample.lean
  ;;
algebra)
  "$py" checks/geometry.py
  "$py" checks/recurrence.py
  for job in 0 1; do "$py" checks/optimizer.py "$job" >> starts.log; done
  test "$(grep -c ^EXIT starts.log)" -eq 72
  grep ^EXIT starts.log > exits.txt
  cmp exits.txt evidence/optimizer.log
  cat exits.txt
  cd work
  for job in k2_scan t1_fish; do cp ../reference/$job.txt $job.py; done
  for job in exact moments locus; do "$py" "$job.py"; done
  "$py" family.py k2_scan.py
  cmp family.csv ../data/family.csv
  "$py" sample_lean.py > Sample.lean
  cmp Sample.lean ../lean/Sample.lean
  for job in 0 1; do "$py" replay.py "$job" >> replay.log; done
  grep ^PARAMS replay.log > params.txt
  cmp params.txt fits.txt
  ;;
numerics)
  cd work
  for b in 256 512; do
    tag=fresh-$b
    "$py" modes.py "$b" > "$tag.jsonl"
    "$py" enclose.py "$tag.jsonl" > "$tag.check"
    "$py" infinite.py "$tag.jsonl" > "$tag.infinite"
    "$py" budget.py "$b" 4096 > "$tag-PN.jsonl"
    "$py" continuum.py "$b" 4096 "$tag-PN.jsonl" > "$tag.continuous"
    "$py" fisher_integral.py "$b" 4096 "$tag-PN.jsonl" > "$tag.fisher"
  done
  "$py" budget.py 256 8192 > fine-PN.jsonl
  "$py" curvature.py 256 4096
  "$py" ../checks/compare_fresh.py
  cd ..
  "$py" checks/roots.py logs/setC-512.jsonl
  "$py" checks/overlap.py
  "$py" checks/fisher.py
  ;;
tables)
  "$py" checks/constants.py
  "$py" checks/tables.py generated
  cmp generated/rounding.tsv evidence/rounding.tsv
  if test -f extracted.txt; then
    "$py" checks/printed.py extracted.txt generated tokens.tsv
    cmp tokens.tsv evidence/tokens.tsv
  fi
  ;;
formal)
  cd lean
  bash check.sh
  ;;
esac
echo "PASS $mode"
