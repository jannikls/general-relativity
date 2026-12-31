#!/usr/bin/env bash
# Run inside a fresh working directory with Moments.lean.
set -euo pipefail
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
base=${MATHLIB_CACHE:?Set MATHLIB_CACHE to the root of a compatible Lake project}
export LEAN_PATH="$PWD:$base/.lake/build/lib/lean:$(echo "$base"/.lake/packages/*/.lake/build/lib/lean | tr ' ' ':')"
lean --version | grep 'version 4.37.1,'
test "$(cat "$base"/.lake/packages/mathlib/lean-toolchain)" = 'leanprover/lean4:v4.37.1'
sha256sum Moments.lean
if grep -En '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by)\b' Moments.lean; then exit 1; fi
lean -j 4 -o Moments.olean Moments.lean
leanchecker -v Moments
printf 'import Moments\n' > CheckMoments.lean
awk '/^theorem / {print "#print axioms Grav."$2}' Moments.lean >> CheckMoments.lean
lean -j 4 CheckMoments.lean > axioms.out
cat axioms.out
n=$(grep -c '^theorem ' Moments.lean)
test "$n" -ge 35
test "$(grep -c "^'Grav.*' " axioms.out)" = "$n"
if grep -vE "does not depend on any axioms|depends on axioms: \[propext, Classical.choice, Quot.sound\]" axioms.out; then exit 1; fi
echo "kernel and axiom checks PASS $n"
i=0
while IFS='|' read -r theorem old new; do
  i=$((i+1))
  fn="Bad$i.lean"
  awk -v t="$theorem" -v old="$old" -v new="$new" '
    /^theorem / {active=$2==t}
    active && !done && index($0,old) {
      k=index($0,old); $0=substr($0,1,k-1) new substr($0,k+length(old)); done=1
    }
    {print}
    END {if(!done)exit 1}' Moments.lean > "$fn"
  first=$(awk -v t="$theorem" '/^theorem / && $2==t {print NR}' "$fn")
  last=$(awk -v t="$theorem" '/^theorem / && $2==t {a=1} /^$/ && a {print NR; exit}' "$fn")
  if lean -j 4 "$fn" > bad.out 2>&1; then echo "SURVIVED $theorem"; exit 1; fi
  line=$(awk -F: '/: error:/ {print $2; exit}' bad.out)
  test "$line" -ge "$first" && test "$line" -lt "$last" || { cat bad.out; exit 1; }
  if grep -Ei 'unknown identifier|unexpected token|maximum recursion|timeout|failed to synthesize|out of memory|unknown module|interrupted' bad.out; then cat bad.out; exit 1; fi
  echo "REJECT $i $theorem   $old -> $new"
  sha256sum "$fn"
  grep -m1 ': error:' bad.out
done <<'MUTATIONS'
spin4_weight|= 1 :=|= 2 :=
spin5_weight|= -9 :=|= -8 :=
spin2_weight|= -6 :=|= -5 :=
high_sign|≤ -9|≤ -10
derivative_equal|1 - 2*l|1 - 3*l
derivative_opp|41 - 2*l|40 - 2*l
cost_split|then 1 else|then 2 else
pol_cone|d+x ≤ b|d+2*x ≤ b
log_ratio|= -Real.log|= Real.log
pole_power|1-e^8|1-e^7
tail_switch|38*C|37*C
kernel_low|n ≤ 18|n ≤ 19
alternating_pair|u/2 ≤|u/1 ≤
narrow_low|1/8|1/7
narrow_high|128*e|127*e
cap_trace|y/4|y/5
packet_budget|≤ L+R :=|≤ L+R-1 :=
critical|4*u|3*u
mix_total|9*(B-D)|8*(B-D)
mix_moment|- 9*|- 8*
mix_action|A-10*C|A-9*C
cap_tail|20*(t*d)|19*(t*d)
dual_at_optimizer|11/4 + 9*t|11/4 + 8*t
cap_lower_fill|r^5 :=|r^4 :=
MUTATIONS
test "$i" = 24
echo "PASS $i live rejections"
