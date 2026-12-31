#!/usr/bin/env bash
# Run inside a fresh working directory with Escape.lean.
set -euo pipefail
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
base=${MATHLIB_CACHE:?Set MATHLIB_CACHE to the root of a compatible Lake project}
export LEAN_PATH="$PWD:$base/.lake/build/lib/lean:$(echo "$base"/.lake/packages/*/.lake/build/lib/lean | tr ' ' ':')"
lean --version | grep 'version 4.37.1,'
sha256sum Escape.lean
if grep -En '\b(sorry|admit|axiom|unsafe|native_decide|implemented_by)\b' Escape.lean; then exit 1; fi
lean -j 4 -o Escape.olean Escape.lean
leanchecker -v Escape
echo 'import Escape' > CheckEscape.lean
awk '/^theorem / {print "#print axioms Escape."$2}' Escape.lean >> CheckEscape.lean
lean -j 4 CheckEscape.lean > extra.out
cat extra.out
test "$(grep -c "^'Escape.*' " extra.out)" = 11
if grep -vE "does not depend on any axioms|depends on axioms: \[propext, Classical.choice, Quot.sound\]" extra.out; then exit 1; fi
echo 'PASS 11'
