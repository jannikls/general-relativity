#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$PWD" PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
date -u
"$py" -c 'import numpy,flint;print(numpy.__version__,flint.__version__,flint.__FLINT_VERSION__)'
for b in 256 512; do
 export BITS=$b
 mkdir -p angular/$b
 (cd angular/$b
  echo "ground $b"; date -u
  "$py" ../../ang.py 0 1 > ang0.txt
  "$py" ../../ang.py 0 1 12 40 72 > angx0.txt
  "$py" ../../tailc.py > tailc.txt
  echo "excited $b"; date -u
  "$py" ../../exc.py 0 1 .55 5 42 16 .006 > excA0.txt
  "$py" ../../exc.py 0 1 5 12.43468 46 16 .0025 > excB0.txt
  echo "samples $b"; date -u
  for i in 0 1 2 3 4; do "$py" ../../gen.py $i >gen$i.txt; done
  "$py" ../../lemtest.py > lemtest.txt
  "$py" ../../spot3.py > diagnostics.txt
 )
done
date -u; echo DONE
