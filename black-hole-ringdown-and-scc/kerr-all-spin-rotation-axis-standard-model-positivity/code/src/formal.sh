#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PATH=$HOME/.elan/bin:$PATH ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
if [ "${1:-}" = all ];then bash src/compile.sh inherited;fi
set -- PoleGeometry PoleAnalysis PoleHigh PoleBudget PoleTable PoleUnion
bash src/compile.sh "$@"
cd lean
export LEAN_PATH="$PWD"
for p in "${MATH_ROOT:?Set MATH_ROOT to a built mathlib project}"/.lake/packages/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$p";done
{
 echo 'import PoleAnalysis'
 echo 'import PoleUnion'
 for m in "$@"; do awk '/^theorem / {print "#print axioms Polar."$2}' "$m.lean";done
} >ProofCheck.lean
n=$(grep -c '^#print axioms ' ProofCheck.lean)
test "$n" -eq 136
lean -j2 ProofCheck.lean >axioms.log 2>&1 || { cat axioms.log;exit 1; }
cat axioms.log
test "$(grep -Ec "^'Polar\." axioms.log)" -eq "$n"
if grep -Ev "^'Polar\.[A-Za-z0-9_']+' (does not depend on any axioms|depends on axioms: \[(Classical.choice|Quot.sound|propext)(, (Classical.choice|Quot.sound|propext))*\])$" axioms.log;then exit 2;fi
echo "KERNEL_OK $n"
cat >Signatures.lean <<'LEAN'
import PoleUnion
#check Polar.allSpins
#check Polar.allFive
#check Polar.lowPair
#check Polar.lowFive
#check Polar.divergesAtZero
#check Polar.divergesAtOne
#print Polar.Evidence
#print Polar.Supplemental
#print Polar.Above
LEAN
lean -j2 Signatures.lean
cd ..
bash src/mutate.sh
