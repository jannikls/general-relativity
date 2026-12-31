#!/usr/bin/env bash
# Use a clean directory in the matching Lean environment.
set -euo pipefail
export LEAN_PATH="$PWD:$LEAN_PATH"
lean --version | grep 'version 4.37.1,'
if grep -nE '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by)\b' Certificate.lean Resonance.lean; then exit 1; fi
lean -j4 -DwarningAsError=true -o Certificate.olean Certificate.lean
lean -j4 -DwarningAsError=true -o Resonance.olean Resonance.lean
{ echo 'import Resonance'
  awk '/^theorem / {print "#print axioms Tides." $2}' Certificate.lean Resonance.lean
} > Dependencies.lean
lean -j4 Dependencies.lean > dependencies.log
cat dependencies.log
n=$(grep -c "^'Tides\." dependencies.log)
test "$n" = 80
if grep -Ev "^'Tides\.[a-zA-Z0-9_]+'.*(does not depend on any axioms|depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\])$" dependencies.log; then exit 2; fi
echo "PASS $n checked declarations"

