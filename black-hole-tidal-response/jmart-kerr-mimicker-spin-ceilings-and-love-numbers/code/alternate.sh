#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
for f in algebra radiation boundary; do
 python3 -Bu independent/$f.py > results/$f.log
 tail -1 results/$f.log
done
python3 -Bu independent/field.py 0 256 384 512 > results/field.log
grep -E 'COMPLETE|zero pairs|maxima' results/field.log
