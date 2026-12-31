#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
mkdir -p evidence
py=${PYTHON:-python3}
"$py" code/contacts.py | xargs -P "${JOBS:-1}" -n 3 "$py" code/contacts.py | LC_ALL=C sort -k1,1n -k2,2n -k3,3n > evidence/blocks.log
for script in volumes check frames flux; do
  "$py" code/"$script".py > evidence/"$script".log
done
