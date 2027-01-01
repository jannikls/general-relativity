#!/usr/bin/env bash
set -euo pipefail
lean=$LEAN_BIN
"$lean" --version | grep 'version 4.37.1,'
files=(Vacuum.lean Rods.lean Spectrum.lean Shooting.lean)
header() { printf '%s\n' 'import Rods' 'import Shooting' 'open Neutral Bubble' 'set_option linter.unusedSimpArgs false'; }
header >Axioms.lean
awk '/^namespace /{ns=$2} /^theorem /{print "#print axioms " ns "." $2}' "${files[@]}" >>Axioms.lean
for m in Baseline Refute Mutations; do
  header >"$m.lean"
  awk -F'|' -v mode="$m" 'NF!=3 || $2==$3 || a[$1]++ {exit 1}
    {p=(mode=="Baseline" ? $2 : $3); if(mode=="Refute") p="¬ (" p ")"
     print "theorem " mode "_" $1 " : " p " := by norm_num [floorK,ph,dip,gw,quad,moment,spin,balance,A,V,B,master,trial_ratio]"}' cases.psv >>"$m.lean"
done
for m in Baseline Refute; do
  awk '/^theorem /{print "#print axioms " $2}' "$m.lean" >> "$m.lean.tmp"
  cat "$m.lean.tmp" >> "$m.lean"
  rm "$m.lean.tmp"
done
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by)\b' "${files[@]}" Baseline.lean Refute.lean Mutations.lean; then exit 1; fi
echo 'No forbidden declarations or proof escapes'
bash build.sh Baseline Refute >controls.log 2>&1 || { cat controls.log; exit 1; }
"$lean" -j2 -M 7000 Axioms.lean >axioms.log
cnt=$(grep -c '^#print axioms ' Axioms.lean)
n=$(wc -l <cases.psv)
test "$cnt" -eq 120 && test "$n" -eq 40 || exit 1
test "$(grep -c 'depend.*axioms' axioms.log)" -eq "$cnt"
test "$(grep -c 'depend.*axioms' controls.log)" -eq "$((2*n))"
awk '/depends on axioms: / {sub(/.*depends on axioms: /,"")
  if ($0 !~ /^\[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]$/) {print "unexpected:",$0; exit 1}}' controls.log axioms.log
echo "$cnt main theorem axiom reports, $n baselines and $n refutations, allowed axioms only"
set +e
"$lean" -j2 -M 7000 Mutations.lean >mutations.log 2>&1
rc=$?
set -e
test "$rc" -eq 1
# Require one unsolved False per case, no other error kind or unrelated diagnostics.
awk -F: -v n="$n" '/^Mutations.lean:/ {
 if ($0 !~ /: error: unsolved goals$/ || $2!=5+i) exit 1
 i++}
 /^⊢ False$/ {j++}
 END{if(i!=n || j!=n) exit 1}' mutations.log
awk -F'|' '{print "REJECT",NR+4,$1}' cases.psv
echo "PASS $n/$n semantically false mutants rejected"
