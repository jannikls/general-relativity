#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd src
for stage in run_rates extra_tail run_angular run_gain run_ledger run_cross run_tails run_checks; do
 echo "$stage"
 bash "$stage.sh" |tee "../results/$stage.log"
done
for b in 256 512;do
 BITS=$b "${PYTHON:-python3}" identity.py >"$b/identity.log"
 "${PYTHON:-python3}" sector.py "$b" > "$b/sector.log"
 for file in ledger.txt cross.txt jobs.txt index.txt debits.txt gain.txt; do cmp "angular/$b/$file" "../logs/${MATCH:-A}/angular/$b/$file"; done
 for file in rates.txt ratesb.txt; do cmp "$b/$file" "../logs/${MATCH:-A}/$b/$file"; done
 echo "PASS release $b"
done
cp -R 256 512 angular ../results/
echo FINISHED
