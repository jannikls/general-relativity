#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PATH=$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH
math=${MATHLIB_PROJECT:?Set MATHLIB_PROJECT to the mathlib project directory}
export LEAN_PATH="$PWD:$(echo "$math"/.lake/packages/*/.lake/build/lib/lean|tr " " ":")"
lean --version
test "$(lean --version | cut -d' ' -f3)" = "4.37.1,"
git -C "$math/.lake/packages/mathlib" rev-parse HEAD
if [ "$1" = base ]; then
set -- Finite Cover Numbers Merger Half Joined Endpoint LocalBounds LowPanels Frequency ModePanels Barrier Comparison BarrierPanels Third Adaptive AdaptivePanels Window WindowPanels Kernel Receipt Reduction CapCover CapRows CapScale Loss ProofData Join
fi
for f in "$@"; do
 sha256sum "$f.lean"
 # Keep linter warnings in the inherited modules. Fail closed on proof holes.
 if grep -En '(^|[^[:alnum:]_])(sorry|admit|sorryAx|axiom)([^[:alnum:]_]|$)' "$f.lean"; then
   echo "Rejected proof placeholder or axiom in $f" >&2
   exit 1
 fi
 log=$(mktemp "$TMPDIR/lean-check.XXXXXXXX")
 trap 'rm -f "$log"' EXIT
 lean -j2 -o "$f.olean" "$f.lean" 2>&1 | tee "$log"
 if grep -Ei 'sorry|admit' "$log" ||
    grep 'depends on axioms:' "$log" | grep -Ev 'depends on axioms: \[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\]$'; then
   echo "Rejected proof dependency in $f" >&2
   exit 1
 fi
 rm -f "$log"
 trap - EXIT
 echo "PASS $f"
done
date -u
