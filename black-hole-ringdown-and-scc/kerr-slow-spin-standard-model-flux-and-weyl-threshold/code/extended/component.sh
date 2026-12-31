#!/bin/bash
set -euo pipefail
ulimit -c 0
export TMPDIR="$PWD"
for j in 4 2 1; do
 for file in src/{nodes,grid,angular,far,ellipse,cone,exterior}.cpp checks/site.cpp extended/cells.cpp; do
   echo "j $j $file"
   "${CXX:-g++}" -O3 -DNDEBUG -pthread -std=c++17 -Isrc -DJJ="$j" "$file" -lflint -lmpfr -lgmp -o probe
   ./probe 256 4 < data/rows.txt
 done
done
