#!/bin/bash
# Run in a fresh copy. Set LIBRARIES to a colon-separated dependency path.
set -eu
cd "$(dirname "$0")"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
if [ -z "${LIBRARIES:-}" ]; then
  root=${MATHLIB:?Set MATHLIB to a built mathlib checkout}
  LIBRARIES="$root/.lake/build/lib/lean"
  for dir in "$root"/.lake/packages/*/.lake/build/lib/lean; do
    LIBRARIES="$LIBRARIES:$dir"
  done
fi
export LIBRARIES
lean --version | grep 'version 4.37.1'
for part in flux tower; do
  if grep -En '(^|[^[:alnum:]_])(sorry|admit|sorryAx|axiom|native_decide)([^[:alnum:]_]|$)' "$part"/lean/*.lean; then exit 1; fi
  (cd "$part/lean"
   if [ "$part" = flux ]; then driver=run.sh; else driver=rebuild.sh; fi
   bash "$driver" > rebuild.log 2>&1
   grep 'POSITIVE_EXIT=0' rebuild.log
   grep 'NEGATIVE_EXIT=1' negative.log
  )
done
export LEAN_PATH="$PWD/flux/lean:$PWD/tower/lean:$LIBRARIES"
lean -j2 Joint.lean > joint.log
cat joint.log
grep -q 'Imported 319 theorem names' joint.log
test "$(grep -c 'Same type' joint.log)" = 1
grep -q 'Same type KNRem.sq_shift and EnvBarrier.sq_up' joint.log
