#!/bin/bash
# Optional candidate generation on Linux. No certificate depends on new floating-point seeds.
set -euo pipefail
cd "$(dirname "$0")/.."
dest=$(mktemp -d "$PWD/locators.XXXXXXXX")
echo "Locator scratch directory $dest"
cp code/{scout.cpp,scout.py,kg_kerr_arb.py,refine.py,tiles.py,extra.py,dd.py,redo.py} "$dest/"
cp data/{base,extra,dd}.csv "$dest/"
cd "$dest"
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1
cp base.csv cases.csv
g++ -std=c++17 -O3 -shared -fPIC scout.cpp -o locator.so
python3 -B scout.py run
awk -F, 'NR==1 || ($3!~/low/ || $2==1 || $1=="NGC" || $1=="Ark") && !($1=="MAXI" && $2!=1 || $1=="OJ" && $2>=3 || $1=="Fair" && $2==4)' seeds.csv >first.csv
python3 -B refine.py
python3 -B extra.py
python3 -B dd.py
tail -n +2 extra.csv >> cases.csv
tail -n +2 dd.csv >> cases.csv
python3 -B tiles.py
python3 -B redo.py
