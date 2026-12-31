#!/bin/bash
set -euo pipefail
out=$1
cd numeric
python3 -B ../checks/widen.py
g++ -std=c++17 -O3 -DNDEBUG -pthread wide.cpp -lflint -lmpfr -lgmp -o wide
shasum -a 256 wide.cpp
for b in 256 512;do
 ./wide "$b" 2 "$b.tree"
 cmp "$b.tree" ../certificates/arm/"$b.tree"
 shasum -a 256 "$b.tree"
done
echo PASS
