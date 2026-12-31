#!/bin/bash
# Run in a disposable directory with the dependencies described in README.md.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
base=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
cleanup_run(){ cd /; rm -rf -- "$tmp" && test ! -e "$tmp" || exit 3; }
trap cleanup_run EXIT
cd "$tmp"
export TMPDIR="$PWD"
case "${1:-}" in
  exact)
    cp "$base"/src/*.py .
    python3 -m venv v
    source v/bin/activate
    python -m pip --disable-pip-version-check install -q --no-cache-dir sympy==1.14.0 python-flint==0.9.0 passagemath-singular==10.8.17
    python -V
    python -m pip --disable-pip-version-check list | grep -E 'sympy|python-flint|passagemath-singular'
    v/lib/python*/site-packages/sage_wheels/bin/Singular --version </dev/null | sed -n '1p'
    for f in held kundt null static wave; do
      python -B "$f.py" > "$f.log"
      cmp "$f.log" "$base/logs/$f.log"
    done
    shasum -a 256 -c "$base/logs/hashes.log"
    cmp metrics.tsv "$base/src/metrics.tsv"
    echo 'Five reference logs and rational input matched'
    cp "$base"/checks/*.py .
    for f in spin optics nonexp controls mutants projections; do
      shasum -a 256 "$f.py"
      python -Bu "$f.py"
    done
    echo 'Exact replay PASS';;
  lean)
    cp "$base"/lean/* .
    bash worker.sh
    bash extra.sh
    echo 'Lean replay PASS';;
  balls|variants)
    cp "$base"/src/{balls.cpp,metrics.tsv,variants.sh} .
    shasum -a 256 balls.cpp metrics.tsv
    "${CXX:-c++}" -O1 -std=c++17 -pthread ${CPPFLAGS:-} ${LDFLAGS:-} balls.cpp -o check -lflint -lmpfr -lgmp
    ./check
    if [ "$1" = variants ]; then bash variants.sh; fi;;
  *) echo 'Usage: bash replay.sh {lean|exact|balls|variants}' >&2; exit 2;;
esac
