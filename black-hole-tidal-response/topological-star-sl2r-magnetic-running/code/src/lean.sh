#!/bin/bash
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=2
export LEAN_PATH="$PWD"
deps=${LEAN_PACKAGES:?Set LEAN_PACKAGES to the parent directory of mathlib}
for d in "$deps"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$d"; done
lean --version | grep 'version 4.37.1,'
git -C "$deps/mathlib" rev-parse HEAD
if grep -nE '\b(axiom|sorry|admit|native_decide|unsafe|sorryAx)\b' src/Certificate.lean; then exit 1; fi
cp src/Certificate.lean Audit.lean
awk '/^theorem /{print "#print axioms Star." $2}' src/Certificate.lean >> Audit.lean
lean -j2 Audit.lean 2>&1 | tee audit.out
test "$(grep -c '^theorem ' src/Certificate.lean)" -eq 73
awk '/^theorem /{print "\047Star." $2 "\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' src/Certificate.lean >core.expected
diff -u core.expected audit.out
