#!/bin/bash
set -euo pipefail
source env.sh
hostname; date -u
mkdir -p variants
for mode in release sanitize; do
 case "$mode" in
 release) flags="-O3 -DNDEBUG";;
 sanitize) flags="-O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer";;
 esac
 export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
 echo "$mode $flags"
 c++ --version | head -1
 for t in rates gaps tailb dtab gaintm; do
  echo "compiling $t"
  c++ -std=c++17 -pthread -DND=4 $flags $extra "src/$t.cpp" -lflint -o "variants/$t"
 done
 for p in 256 512; do
  f=variants/$mode$p
  echo "bits $p"
  python3 src/sample.py "$p" >"$f.rows"
  variants/gaintm "$p" 0 1 <"$f.rows" >"$f.gain"
  awk '$2<=0{exit 1}END{if(NR!=16)exit 2}' "$f.gain"
  sed -n '1p;1076p;2159p;2160p;2592p;2640p' data/ltabrows.txt | variants/dtab "$p" 0 1 .026 0 .025 >"$f.loss"
  CF=22 CW=.085 CP=45 variants/dtab "$p" 0 1 .002 0 .025 < <(sed -n '1p;615p;704p' data/ltabrowsx.txt) >"$f.upper"
  variants/rates "$p" 1 0 271 >"$f.rates"
  variants/tailb "$p" 1 65 109 >"$f.tail"
  grep -q '113040 undecided 0' "$f.tail"
  awk 'NR%100==1' data/grid.txt | variants/gaps "$p" >"$f.gaps"
  awk '$4!=1{exit 1}END{if(NR!=179)exit 2}' "$f.gaps"
  wc -l "$f".*
  date -u
 done
 for t in gaps rates; do
  if variants/$t 128 1 </dev/null; then echo failed-guard;exit 1;fi
  echo "$t rejected 128"
 done
 if variants/rates 256 2; then exit 1;fi
 echo 'rates rejected two threads'
done
for p in 256 512;do
 for f in gain loss upper gaps rates tail;do cmp variants/release$p.$f variants/sanitize$p.$f;done
done
echo CPP-CHECK-OK;date -u
