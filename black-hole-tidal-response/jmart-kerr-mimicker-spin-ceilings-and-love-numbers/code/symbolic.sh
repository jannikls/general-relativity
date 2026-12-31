#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
o=$PWD/results
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -B -c 'import sys,sympy,flint;print(sys.version,sympy.__version__,flint.__version__)'
(cd multipoles/src
 cp running.json orig.json; cp pairs.csv orig.csv
 for f in exact binary reduce extensions; do python3 -Bu "$f.py" > "$o/scalar-$f.log"; echo "$f done"; done
 cmp running.json orig.json; cmp pairs.csv orig.csv)
(cd tides/src; for f in orbit flux bolt envelope forecast; do python3 -Bu "$f.py" > "$o/tidal-$f.log"; echo "$f done"; done)
(cd lift
 sha256sum -c SEEDS > "$o/reference.log"
 echo 'Compared all seed digests with release inventory' >> "$o/reference.log"
 cp -R data original
 for m in 0 1 2; do python3 -Bu src/seed.py "$m" > "$o/seed$m.log"; cmp "data/coef$m.json" "original/coef$m.json"; echo "coef$m identical"; done
 for f in love readout phase; do python3 -Bu "src/$f.py" > "$o/$f.log"; done
 cmp data/systems.json original/systems.json; echo 'systems identical'
 for m in 1 2; do python3 -Bu src/identities.py "$m" > "$o/ids$m.log"; done
 python3 -Bu src/check.py 0 > "$o/exact.log")
echo COMPLETE
