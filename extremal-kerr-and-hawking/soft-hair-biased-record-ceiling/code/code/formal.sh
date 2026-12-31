#!/bin/sh
set -eu
. ./lean_env.sh
export TMPDIR="$PWD"
sha256sum Certificate.lean Entropy.lean
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide)\b' Certificate.lean Entropy.lean; then exit 1;fi
for name in Certificate Entropy; do
  /usr/bin/time -f 'rss_kib=%M' lean -j2 -DwarningAsError=true -o "$name.olean" "$name.lean"
done
printf 'import Entropy\n' > Axioms.lean
awk '$1=="theorem"{print "#print axioms Hair."$2}' Certificate.lean Entropy.lean >> Axioms.lean
lean -j2 -DwarningAsError=true Axioms.lean > ax.log
cat ax.log
n=$(grep -c '^#print axioms' Axioms.lean)
test "$n" -eq 53
test "$(grep -c 'depends on axioms:' ax.log)" = "$n"
sed 's/^.*depends on axioms: //;s/propext//g;s/Classical.choice//g;s/Quot.sound//g;s/[][ ,]//g' ax.log > remaining
if grep -q '[^[:space:]]' remaining; then cat remaining;exit 1;fi
echo "PASS $n theorems"
