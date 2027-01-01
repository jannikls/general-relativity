#!/bin/bash
# Compile each altered statement in its own file beside the baseline.
set -eu
bash check.sh Weyl.lean > accepted.log 2>&1
test "$(grep -c 'depends on axioms' accepted.log)" = "$(grep -c '^theorem ' Weyl.lean)"
! grep -Eq 'sorryAx|warning:|error:' accepted.log || exit 1
trial=0
while IFS='|' read -r name before after; do
  trial=$((trial+1))
  line=$(grep -n "^theorem $name " Weyl.lean | cut -d: -f1)
  test -n "$line"
  sed "${line}s@${before}@${after}@" Weyl.lean > "Trial$trial.lean"
  if cmp -s Weyl.lean "Trial$trial.lean"; then echo "mutation absent $name"; exit 1; fi
  if bash check.sh "Trial$trial.lean" > "Trial$trial.log" 2>&1; then echo "survived $name"; exit 1; fi
  error=$(grep -m1 'error' "Trial$trial.log")
  case "$error" in *"Trial$trial.lean:$line:"*) ;; *) echo "unexpected error $error"; exit 1;; esac
  echo "REJECT $trial $name [$before -> $after] $error"
done <<'MUTATIONS'
electric_eq|36/25|35/25
magnetic_eq|9/10|9/11
oct_eq|139|138
oct_e_ratio|275|276
oct_b_relation|645|644
electric_positive|0 < E|0 > E
electric_oct_positive|0 < P|0 > P
b_zero|10\*z|11*z
q_zero|86\*z|87*z
b_pos|9\*y|8*y
q_neg|139\*y|141*y
dual_recover|672|670
cubic_direction|5\*E|6*E
combined_identity|2016|2015
e_cancel|36|37
b_cancel|108|107
log_invariant|7\*Lm|6*Lm
ckms_B|384|96
rw2|3/8|3/16
rw3|5/96|5/48
raw_subtraction|45/4|44/4
shadow_zero|208|207
thermo_diff|y/4|y/8
extremal_inversion|74/5|296/5
MUTATIONS
echo "all $trial mutations rejected"
