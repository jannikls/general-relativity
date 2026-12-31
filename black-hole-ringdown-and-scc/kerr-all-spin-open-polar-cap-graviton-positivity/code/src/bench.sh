#!/bin/bash
set -euo pipefail
CXXFLAGS="-std=c++17 -O3 -pthread"
case $(uname) in
Darwin) CXXFLAGS="$CXXFLAGS -I/opt/homebrew/include -L/opt/homebrew/lib"; export CLANG_MODULE_CACHE_PATH=$TMPDIR/clang ;;
esac
for n in 3 4; do
 for t in gaintm dtab; do c++ $CXXFLAGS -DND=$n src/$t.cpp -lflint -o "$t$n"; done
 echo $n
 time head -n 6 data/gain.rows | ./gaintm$n 256 0 1
 time sed -n '194,197p;1690,1693p' data/ltabrows.txt | ./dtab$n 256 0 1 .0001 0 .04
done
