#!/bin/bash
# Execute in a fresh copy. The polynomial generators rewrite the data files.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python operators.py
python independent.py
(
 cd triangle
 python obstruction.py
 python derive.py
 python reference_ang.py
 mkdir generated
 cp ../lean/*.lean generated/
 python mutate.py generated
 for f in Witnesses.lean Mutations.lean.in cases.tsv; do cmp "generated/$f" "../lean/$f"; done
)
(
 cd strip
 shasum -a 256 *.dat > originals
 python generate.py
 python frontier.py
 shasum -a 256 -c originals
 python identities.py
)
bash controls.sh
