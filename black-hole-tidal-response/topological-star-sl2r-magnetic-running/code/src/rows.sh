#!/bin/bash
set -euo pipefail
export PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=2 LEAN_PATH="$PWD"
deps=${LEAN_PACKAGES:?Set LEAN_PACKAGES to the parent directory of mathlib}
for d in "$deps"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$d"; done
lean --version | grep 'version 4.37.1,'
if grep -nE '\b(axiom|sorry|admit|native_decide|unsafe|sorryAx)\b' src/Supergravity.lean; then exit 1; fi
cp src/Supergravity.lean Bands.lean
awk '/^theorem /{print "#print axioms Resonance." $2}' src/Supergravity.lean >> Bands.lean
lean -j2 Bands.lean >rows.log 2>&1 || { head -50 rows.log; exit 1; }
test "$(grep -c '^theorem ' src/Supergravity.lean)" -eq 142
awk '/^theorem /{print "\047Resonance." $2 "\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' src/Supergravity.lean >rows.expected
diff -u rows.expected rows.log
tail -3 rows.log
