#!/bin/bash
set -eu
lean=${LEAN_BIN:-lean}
export TMPDIR=$PWD
version=$("$lean" --version)
echo "$version"
[[ $version == *"version 4.37.1,"*"6be762c4573d467cf3159beda61a8e74cc269a36"* ]]
test "$(grep -c '^theorem ' OverExtremalKerr.lean)" = 95
test "$(grep -c '^theorem ' Bounds.lean)" = 72
cat OverExtremalKerr.lean > Kernel.lean
tail -n +2 Bounds.lean >> Kernel.lean
awk '/^theorem /{print "#print axioms OverExtremalKerr."$2}' OverExtremalKerr.lean Bounds.lean >> Kernel.lean
"$lean" -j1 -DwarningAsError=true Kernel.lean > kernel.log 2>&1 || { head -150 kernel.log; exit 1; }
awk '/^theorem / {print "\047OverExtremalKerr."$2"\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' Kernel.lean > expected.log
cmp expected.log kernel.log
if grep -E 'sorry|admit|^axiom |native_decide|unsafe ' Kernel.lean kernel.log; then exit 1; fi
echo "Kernel accepted 167 declarations"
for extra in 0 1; do
if [[ $extra == 1 ]]; then
  mkdir additional
  cp Kernel.lean mutations.awk OverExtremalKerr.lean Bounds.lean additional/
  cd additional
  expected=15
else
  expected=102
fi
cp Kernel.lean Negative.lean
awk -v extra="$extra" -v base="$(wc -l < Kernel.lean)" -f mutations.awk OverExtremalKerr.lean Bounds.lean >> Negative.lean
if "$lean" -j1 -DmaxErrors=400 Negative.lean > negative.log 2>&1; then exit 1; fi
awk -v expected="$expected" '
NR==FNR {if(seen[$1]++ || $2>$3 || $2<=last)bad=1; last=$3
 name[NR]=$1; for(i=$2;i<=$3;i++) owner[i]=NR; n=NR; next}
/error:/ {split($1,f,":"); i=owner[f[2]]; if(!i){print $0;bad=1}else {rejected[i]++;why[i]=$0}}
END{for(i=1;i<=n;i++){if(!rejected[i]){bad=1;print "survived", name[i]}else print name[i],why[i]}
 if(bad || n!=expected)exit 1; print "rejected",n,"of",n}
' mutants.idx negative.log > mutations.log || { cat mutations.log; exit 1; }
tail -1 mutations.log
done
