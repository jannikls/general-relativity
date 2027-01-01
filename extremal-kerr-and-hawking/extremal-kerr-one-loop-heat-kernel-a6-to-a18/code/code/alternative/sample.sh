#!/bin/bash
set -euo pipefail
python -c 'if not __debug__: raise SystemExit("Disable optimized Python before verification")'
g++ -std=c++17 -O3 -pthread code/alternative/jet.cc -o jet -lgmpxx -lgmp
python code/alternative/shifted.py > shifted
python - > points <<'PY'
import random
points=[(a,b) for a in range(-23,1) for b in range(1,24) if a!=-b]
random.Random(724961).shuffle(points)
for a,b in points[:224]: print(a,b)
PY
./jet 9 two < points > fresh.txt
LC_ALL=C sort fresh.txt > collected
LC_ALL=C sort data/alternative/independent.txt | cmp - collected
