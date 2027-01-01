#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
args=()
if [[ $(uname -s) == Darwin ]]; then args=(-I/opt/homebrew/include -L/opt/homebrew/lib); else ulimit -v 1100000; fi
for job in partition compare; do
 c++ -std=c++17 -O3 -DNDEBUG -pthread "$job.cpp" "${args[@]}" -lflint -lmpfr -lgmp -o "$job"
done
for bits in 256 512; do
 ./compare "$bits" >"jets$bits.txt"
 cmp midpoints.txt "jets$bits.txt"
 ./partition "$bits" ../partition.txt
 echo "PASS $bits bits, twelve scalar jets"
done
head -n 15 ../partition.txt > short.txt
if ./partition 256 short.txt >err.log 2>&1;then exit 2;fi
grep -q 'truncated partition' err.log
echo 'PASS incomplete partition rejected'
