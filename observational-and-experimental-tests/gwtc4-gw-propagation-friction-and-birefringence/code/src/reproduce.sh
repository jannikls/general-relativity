#!/usr/bin/env bash
# Run from a working copy of the archive root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "${1:-}" in
  tables)
    t=$(mktemp -d)
    trap 'rm -rf -- "$t"' EXIT
    cp src/Certificates.lean "$t/deposited"
    python3 src/validate.py
    cmp src/Certificates.lean "$t/deposited"
    echo "Closed statements match"
    ;;
  reduce)
    python3 src/inputs.py --numerical
    python3 src/control.py
    python3 src/sirens.py
    python3 src/catalog.py
    ;;
  independent)
    python3 src/inputs.py --numerical
    t=$(mktemp -d)
    trap 'rm -rf -- "$t"' EXIT
    cp -R src results "$t/"
    ln -s "$PWD/data" "$t/data"
    (cd "$t"; python3 src/sirens.py)
    cp "$t"/results/{draws,bright}.txt results/
    shasum -a 256 -c receipts/derived.sha256
    mkdir -p out
    python3 checks/products.py | tee out/products.log
    python3 checks/compare.py
    python3 checks/sensitivity.py
    python3 checks/balls.py
    ;;
  arb)
    python3 src/inputs.py --sirens
    t=$(mktemp -d)
    trap 'rm -rf -- "$t"' EXIT
    mkdir -p "$t/src" "$t/results"
    cp src/{catalog.py,sirens.py,propagation.cpp} "$t/src/"
    cp results/{folded,original3,updated,ssb}.csv "$t/results/"
    ln -s "$PWD/data" "$t/data"
    cp checks/arb.sh "$t/"
    dest=$PWD
    (cd "$t"; python3 src/sirens.py
     cmp results/inventory.csv "$dest/results/inventory.csv"
     shasum -a 256 -c "$dest/receipts/derived.sha256"
     bash arb.sh 2>&1 | tee "$t/arb.log")
    mkdir -p run
    cp "$t/out/"*.csv "$t/arb.log" run/
    ;;
  lean)
    source src/lean_env.sh
    t=$(mktemp -d)
    trap 'rm -rf -- "$t"' EXIT
    cp src/{Propagation.lean,Certificates.lean,proofcheck.py} "$t"
    cp checks/lean.py "$t"
    (cd "$t"; python3 proofcheck.py; python3 lean.py)
    ;;
  *) echo "Use tables, reduce, independent, arb or lean" >&2; exit 2;;
esac
