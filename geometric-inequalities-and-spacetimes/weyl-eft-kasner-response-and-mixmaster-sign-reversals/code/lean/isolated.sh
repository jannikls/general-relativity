#!/usr/bin/env bash
set -eu
export LEAN_PATH="$PWD"
for path in "${MATHLIB_PROJECT:?Set MATHLIB_PROJECT}"/.lake/packages/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$path"
done
test ! -e Kasner.olean
test "$(git -C "$MATHLIB_PROJECT/.lake/packages/mathlib" rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
bash check.sh
awk 'NR==FNR{src[FNR]=$0;next} /^theorem /{name=$2} src[FNR]!=$0 {print name,FNR}' Kasner.lean Mutants.lean > changes
test "$(wc -l <changes)" = 20
while read -r name line; do
  awk -v n=$line 'NR==FNR{if(FNR==n)m=$0;next} {print (FNR==n ? m : $0)}' Mutants.lean Kasner.lean > Single.lean
  echo "BEGIN $name $line"
  diff -U0 Kasner.lean Single.lean || test $? = 1
  if lean -j 1 Single.lean > one.log 2>&1; then echo FALSE_ACCEPT; exit 1; fi
  cat one.log
  if grep -Ei 'timeout|heartbeat|unknown identifier|unexpected token|failed to synthesize|sorry|admit' one.log; then exit 1; fi
  awk -v t="$name" 'NR==FNR{if($1=="theorem")th=$2; loc[FNR]=th; next}
  /error:/{split($0,a,":"); if(a[1]!="Single.lean" || loc[a[2]]!=t)exit 1; n++} END{if(!n)exit 1}' Single.lean one.log
  echo "REJECTED $name"
done < changes
date -u
echo "PASS all 20 isolated"
