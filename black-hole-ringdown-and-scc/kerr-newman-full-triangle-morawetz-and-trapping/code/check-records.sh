#!/bin/bash
# Cross-check the archived subdivisions, then evaluate the original pencil at all centers.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python triangle/trees.py receipts
(cd strip && python coverage.py ../receipts)
for b in 256 512; do
 cmp "receipts/arm.$b.tree" "sanitized/sanitized.$b.tree"
 for dataset in legacy base frontier high; do
   a=receipts/arm-$b-$dataset.log
   s=sanitized/sanitized-$b-$dataset.log
   grep -q 'failed=0 ' "$s"
   grep -q "arb_bits=$b " "$s"
   diff <(sed '1d;$d' "$a") <(sed '1d;$d' "$s")
 done
done
c++ -O3 -DNDEBUG -std=c++17 -pthread triangle/cover.cpp -lflint -lmpfr -lgmp -o probe
python mesh.py
