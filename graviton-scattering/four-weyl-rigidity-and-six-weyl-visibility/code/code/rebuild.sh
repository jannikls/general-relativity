#!/bin/bash
set -euo pipefail
test ! -e evidence
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LC_ALL=C
PY=${PY:-python3}
"$PY" -c 'if not __debug__: raise SystemExit("disabled assertions: unset PYTHONOPTIMIZE")'
mkdir evidence
$PY code/ranks.py | xargs -P5 -n3 "$PY" code/ranks.py | sort -n -k1,1 -k2,2 -k3,3 > evidence/ranks.log
$PY code/ranks.py | awk '$1<=14&&$3==0{print $1,$2}' | xargs -P4 -n2 "$PY" code/extra.py | sort -n -k1,1 -k2,2 -k3,3 > evidence/extra.log
for f in crossing fixed identities ore casimir verify; do "$PY" code/"$f".py > evidence/"$f".log; done
"$PY" code/collect.py > evidence/counts.log
for i in 1 2; do "$PY" code/examples.py "$i" 5; done > evidence/source_q.log
