#!/bin/bash
# Run in a fresh directory with lean on PATH and prebuilt Mathlib in LEAN_PATH.
set -euo pipefail
: "${LEAN_PATH:?Supply the library search path for Mathlib}"
lean --version | tee version.log
grep -Fq '4.37.1' version.log
grep -Fq '6be762c4573d467cf3159beda61a8e74cc269a36' version.log
if grep -Ew 'sorry|admit|sorryAx|axiom|unsafe|native_decide' KerrOptics.lean; then exit 3; fi
cp KerrOptics.lean Proofs.lean
awk '/^theorem / {print "#print axioms KerrOptics."$2}' KerrOptics.lean >>Proofs.lean
lean -j2 Proofs.lean >axioms.log
perl mutate.pl write
if lean -j2 Faults.lean >errors.log 2>&1; then exit 2; fi
perl mutate.pl check
perl controls.pl
cmp axioms.log independent-axioms.log
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' axioms.log)" = 141
grep -Fx "'KerrOptics.enhancementQuartic' depends on axioms: [propext]" axioms.log
