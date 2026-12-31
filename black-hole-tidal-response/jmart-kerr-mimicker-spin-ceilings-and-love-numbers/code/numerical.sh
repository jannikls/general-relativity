#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
export PYTHONDONTWRITEBYTECODE=1
python3 -B -c 'import flint; print(flint.__version__,flint.__FLINT_VERSION__)'
for b in 256 384 512; do
 (cd multipoles/src; python3 -Bu balls.py "$b" > "../../results/moments-$b.log")
 tail -1 "results/moments-$b.log"
done
python3 -Bu tides/src/balls.py > results/tides.log
grep 'precision .* PASS' results/tides.log
python3 -Bu lift/src/check.py 256 384 512 > results/fields.log
tail -1 results/fields.log
