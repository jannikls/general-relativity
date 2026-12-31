#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
build=$1
d=$(mktemp -d ".mutations.XXXXXXXX")
trap 'rm -rf -- "./$d"' EXIT
export PATH="$HOME/.elan/bin:$PATH" ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
for lib in "$build"/.lake/packages/*/.lake/build/lib/lean; do export LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$lib"; done
lean --version | grep 'version 4.37.1'
shasum -a 256 Regge.lean
if grep -En 'sorry|admit|^axiom|unsafe|set_option' Regge.lean; then exit 1; fi
lean -DwarningAsError=true Regge.lean | tee "$d/axioms"
test "$(grep -Fc '[propext, Classical.choice, Quot.sound]' "$d/axioms")" = 6
reject(){
 echo "Mutation $1: $2"
 sed "$2" Regge.lean >"$d/Check.lean"
 if cmp -s "$d/Check.lean" Regge.lean || lean -DwarningAsError=true "$d/Check.lean" >"$d/diagnostic" 2>&1; then exit 1; fi
 grep 'error:' "$d/diagnostic"
 head -15 "$d/diagnostic"
 echo "REJECTED $1"
}
reject wrong_horizon 's@a/(2\*@a/(3*@'
reject extend_branch 's/hy : y ≤ 1\/2/hy : y ≤ 1/'
reject equality 's/x < horizon a ↔/x ≤ horizon a ↔/'
reject lose_factor 's@G\*L/(2\*w) < T@G*L/w < T@'
reject bad_box 's/Ghi\*Lhi < 2/Ghi*Lhi < 3/'
reject negative_log 's/hL : 0 ≤ L/hL : -1 ≤ L/'
