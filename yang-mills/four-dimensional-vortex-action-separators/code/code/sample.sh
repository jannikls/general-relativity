#!/bin/bash
# Keep replica zero (one full ladder per size and mode). Main + three std::threads.
set -euo pipefail
export CLANG_MODULE_CACHE_PATH="$PWD/mod"
grep -E '  logs/(primary|control).txt' SHA256SUMS | shasum -a 256 -c -
cp code/ladder.cpp primary.cpp
grep 'threads.emplace_back' primary.cpp | grep 'i<3;'
sed -e 's/constexpr double beta=2.4/constexpr double beta=0.8/' -e 's/9200401/19200401/' -e 's/)simulate(j,/)if(j%3!=0)simulate(j,/' primary.cpp > secondary.cpp
run() {
  local name=$1 archive=$2 expected=$3
  shift 3
  clang++ -std=c++17 -O3 -mcpu=native -pthread "$name.cpp" -o "$name"
  echo "$name single ladder, burn, retained, bins: 1 $*"
  "./$name" 1 "$@" > fresh.txt
  LC_ALL=C sort fresh.txt > now.txt
  awk 'NR > 2 && $3 == 0' "logs/$archive.txt" | LC_ALL=C sort > before.txt
  test "$(wc -l < now.txt)" -eq "$expected"
  shasum -a 256 now.txt before.txt
  cut -d' ' -f1-6 now.txt
  cmp now.txt before.txt
  echo "MATCH $expected complete ladder rows"
}
run secondary control 8 500 1500 20
run primary primary 12 600 2000 32
