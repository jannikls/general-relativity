#!/bin/bash
# Secondary proof diagnostics, compiled separately from the table producers.
set -euo pipefail
mkdir -p guard
cp src/{kernel,ball,base}.hpp guard/
sed -e 's/if(!(0<b2))return y;/check(0<b2,"core frame");/' -e 's/^  return y;/  check(A(-10000)<y,"core sentinel");return y;/' src/ctr.hpp >guard/ctr.hpp
sed -e 's/if(!(0<b2))return r;/check(0<b2,"tail frame");/' -e 's/^  return r;}/  check(A(-10000)<r,"tail sentinel");return r;}/' src/rates.cpp >guard/rates.cpp
sed 's/A af=ab(f),Li=/A af=ab(f);check(0<af,"nonzero scaled f");A Li=/' src/tailb.cpp >guard/tailb.cpp
grep -n 'sentinel\|frame"\|scaled f' guard/{ctr.hpp,rates.cpp,tailb.cpp}
CXXFLAGS="-std=c++17 -O2 -pthread"
case $(uname) in
Darwin) CXXFLAGS="$CXXFLAGS -I/opt/homebrew/include -L/opt/homebrew/lib"; export CLANG_MODULE_CACHE_PATH=$TMPDIR/clang ;;
esac
for t in rates tailb;do c++ $CXXFLAGS guard/$t.cpp -lflint -o guard/$t; done
worker(){
 local p=$1
 guard/tailb "$p" 1 65 109 >guard/tail$p.txt
 cmp guard/tail$p.txt results/tail$p.txt
 guard/rates "$p" 1 >guard/rates$p.txt
 cmp guard/rates$p.txt results/rates$p.txt
 echo "PASS: $p rows identical"
}
date -u
worker 256 &
j=$!
worker 512
wait "$j"
date -u
