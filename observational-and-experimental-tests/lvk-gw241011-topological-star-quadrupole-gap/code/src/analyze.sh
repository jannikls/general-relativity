#!/usr/bin/env bash
set -euo pipefail
export FLINT_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "$1" in check|science|data) ;; *) exit 2 ;; esac
python src/guard.py reference
python src/check.py evidence
if [ "$1" = check ]; then exit 0; fi
bash src/arb.sh
python src/exact.py >exact.log
cat exact.log
python src/fisher.py >fisher.log
cat fisher.log
python src/guard.py science
cp evidence/hist.tsv .
python src/figure.py
cmp diagnostic.svg evidence/diagnostic.svg
if [ "$1" = data ]; then
  python src/sources.py evidence/sources.tsv
  cp evidence/sources.tsv .
  python src/catalog.py >catalog.log
  python src/highspin.py >highspin.log
  python src/figure.py
  python src/check.py .
  for f in events.tsv population.tsv hist.tsv; do cmp "$f" "evidence/$f"; done
fi
