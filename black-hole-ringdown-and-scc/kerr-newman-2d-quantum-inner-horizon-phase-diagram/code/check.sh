#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
base=$PWD
t=$(mktemp -d)
trap 'rm -rf -- "$t"' EXIT
mkdir "$t"/{p,c,i}
cp phase/{src/*.py,evidence/*} "$t/p/"
cp cone/{src/*.py,evidence/*,lean/*,latitude.svg} "$t/c/"
cp independent/independent.py "$t/i/"
(cd "$t/p"
 python3 -O compare.py
 python3 -O figure.py > plot
 cmp plot "$base/phase/phase.svg"
 python3 -O extrapolate.py > extrapolated
 cmp extrapolated kerr-extrapolation.txt)
(cd "$t/c"
 python3 -O mutations.py check > mutation-audit.log
 python3 -O verify.py
 python3 -O brackets.py > br
 cmp br Bounds.lean
 python3 -O mutations.py
 for f in Controls.lean Mutants.lean targets.tsv; do cmp "$f" "$base/cone/lean/$f"; done
 python3 -O figure.py > plot
 cmp plot latitude.svg)
(cd "$t/i"
 python3 -O independent.py > roots
 cmp coeffs "$base/independent/data/coeffs"
 for f in "$base"/independent/data/roots-*; do cmp roots "$f"; done)
python3 -O receipts.py
