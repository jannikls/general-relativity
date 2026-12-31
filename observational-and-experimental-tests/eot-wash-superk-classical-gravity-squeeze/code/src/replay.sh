#!/bin/bash
# Run from the extracted archive root. The optional FLINT_FLAGS variable
# contains compiler options for nonstandard include and library locations.
set -euo pipefail
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
export CLANG_MODULE_CACHE_PATH="$d/cache" TMPDIR="$d"
cp data/torque.csv "$d"
case "$1" in
 arb)
   cp src/{check.cpp,*.hpp} data/{angles,efficiency}.csv results/stations.in "$d"
   cd "$d"
   export ASAN_OPTIONS="halt_on_error=1:quarantine_size_mb=32"
   export UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"
   for b in Release San; do
     extra=(-O3 -DNDEBUG)
     if [[ "$b" == San ]]; then
       extra=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all)
     fi
     clang++ -std=c++17 -Wall -Wextra -Werror "${extra[@]}" ${FLINT_FLAGS:-} check.cpp -lflint -o checker
     for bits in 256 512; do
       echo "BEGIN $b $bits"
       ./checker "$bits" | tee block
       grep -qx PASS block
       echo "END $b $bits"
     done
   done ;;
 toys)
   cp src/toys.cpp results/toys.in results/toys.csv "$d"
   cd "$d"
   clang++ -O3 -std=c++17 -pthread toys.cpp -o toys
   ./toys 64000 18 > replay.csv
   cmp replay.csv toys.csv
   echo '97 rows match' ;;
 *) echo 'Usage: bash src/replay.sh arb|toys' >&2; exit 2 ;;
esac
