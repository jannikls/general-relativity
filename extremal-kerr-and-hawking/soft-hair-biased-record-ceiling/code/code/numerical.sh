#!/bin/sh
set -eu
py=${PYTHON:-python3}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
"$py" -V
"$py" -B -c "import flint; assert flint.__version__=='0.9.0' and __debug__"
for bits in 256 512; do
    "$py" -Bu certify.py "$bits"
    "$py" -Bu scalars.py "$bits"
    "$py" -Bu independent.py "$bits"
done
echo 'PASS both precisions and both implementations'
