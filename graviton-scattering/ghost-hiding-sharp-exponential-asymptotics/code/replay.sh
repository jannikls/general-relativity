#!/usr/bin/env bash
# Run on a compute host with the required tools and libraries installed.
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
tmp=$(mktemp -d "${TMPDIR:-/tmp}/signed.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$tmp"
case ${1:-} in
  lean)
    cp "$base"/*.lean "$base"/{check-lean.sh,mutations.txt} .
    bash check-lean.sh
    test "$(grep -c 'depends on axioms' proof/axioms.log)" -eq 60
    test "$(grep -c REJECTED proof/mutations.tsv)" -eq 21
    for f in axioms.log mutations.tsv; do cmp "proof/$f" "$base/evidence/lean/$f"; done
    ;;
  arb|cross|mutations)
    cp "$base"/{bounds.cpp,README.md,cross.py,mutate.py} .
    cp "$base"/evidence/linux-b/*.tsv .
    for b in 256 512; do
      for data in "$base"/evidence/*/"$b.tsv"; do cmp "$b.tsv" "$data"; done
    done
    case "$1" in
      arb)
        c++ -std=c++17 -O2 bounds.cpp -lflint -lmpfr -lgmp -o bounds
        for b in 256 512; do ./bounds "$b" > test.tsv; cmp test.tsv "$b.tsv"; done ;;
      cross) "${PYTHON:-python3}" -B cross.py ;;
      mutations) "${PYTHON:-python3}" -B mutate.py ;;
    esac ;;
  *) echo "Usage: bash replay.sh lean|arb|cross|mutations" >&2; exit 2 ;;
esac
echo PASS
