#!/bin/bash
# New, private, per-host product set. No staged numerical input.
set -euo pipefail
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1:quarantine_size_mb=32
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
case "$1" in
alphaBox) cc=(clang++ -I/opt/homebrew/include -L/opt/homebrew/lib); libs=(-lflint);;
gammaBox) cc=(g++); libs=(-lflint -lmpfr -lgmp);;
*) exit 2;;
esac
"${cc[0]}" --version
test ! -e ratesK256 && test ! -e nodes256 && test ! -e grid256
test -z "$(find . -name 'rates*')"
if grep -R -E 'omp\.h|pragma omp|assert\(' src src2;then exit 2;fi
for cfg in release sanitize;do
 args=(-std=c++17 -pthread -DNDEBUG)
 if [[ $cfg == release ]];then
   args+=(-O3)
   mkdir strict
   sed 's/if(!(0<b2))return y;/check(0<b2,"bad frame");/' src/ctr.hpp >strict/ctr.hpp
   grep -q 'bad frame' strict/ctr.hpp
   cp src/{fark,farm,overlap}.cpp strict/
   files=(src/nodes src/grid strict/fark src/k2 src/iv src2/angular src/outer3 src2/cover src/exterior strict/farm strict/overlap)
 else
   args+=(-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all)
   files=(src/iv src/k2 src2/angular src/outer3 src2/cover src/farmp src/matching src/exterior)
 fi
 echo "$cfg flags ${args[*]}"
 for path in "${files[@]}";do
   op=${path##*/}
   echo "BEGIN $cfg $op $(date -u)"
   opts=(-Isrc)
   case "$op" in angular|outer3|cover) opts+=(-DJJ=4 -DFINITE);;esac
   "${cc[@]}" "${args[@]}" "${opts[@]}" "$path.cpp" -o exe "${libs[@]}"
   run(){ echo "RUN $op $*"; ./exe 256 2 "$@" >"$cfg.$op" || { tail "$cfg.$op";exit 6; }; tail -3 "$cfg.$op"; }
   case "$op" in
    k2)
      if [[ $cfg == release ]];then run 0 20;test "$(grep -c ' PASS$' "$cfg.$op")" = 20; grep '^cert ' "$cfg.$op";else run 6 7;grep -q ' PASS$' "$cfg.$op";fi;;
    iv)
      if ./exe 128 1 >negative 2>&1;then exit 3;fi
      grep 'FAILED prec' negative
      run 1 320; grep '^0 12 ' "$cfg.$op"
      sed 's/d<A(ci\[k%20\])/d<A(1)/' src/iv.cpp >src/adverse.cpp
      grep -q 'd<A(1)' src/adverse.cpp
      "${cc[@]}" "${args[@]}" src/adverse.cpp -o invalid "${libs[@]}"
      if ./invalid 256 1 1 1 >negative 2>&1;then exit 3;fi
      grep 'FAILED I4 ceiling' negative;;
    angular) run; grep '1300 angular slabs' "$cfg.$op"; shasum -a 256 finite256;;
    outer3) run 30 100 30 11;grep ' PASS' "$cfg.$op";;
    cover)
      if [[ $cfg == release ]];then
        run 2 -1 0 1; grep -q '^rows done 84$' "$cfg.$op"
        grep '^row14 ' "$cfg.$op" | LC_ALL=C sort
      else
        for chart in 0 1;do run 2 "$chart" 0 1 0 10;grep -q '^rows done 1$' "$cfg.$op";done
      fi;;
    farm) run 9; run 20;;
    overlap) run 60 0;run 240 1;;
    farmp) run 9 1;head -2 "$cfg.$op";;
    grid|nodes|fark) run; name=$op; if [[ $op == fark ]];then name=ratesK;fi;shasum -a 256 "${name}256";;
    *) run;;
   esac
   echo "PASS $cfg $op $(date -u)"
 done
done
