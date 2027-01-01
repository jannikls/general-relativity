#!/bin/bash
# Secondary reproduction of upstream Lean only, from lean/ on formal.
set -euo pipefail
source env.sh
mkdir -p ../logs
cp ../data/upstream/controls/A8KERR.lean .
"$lean" -j2 A8KERR.lean > ../logs/upstream-lean.log
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' ../logs/upstream-lean.log)" -eq 7
mkdir -p original
cp ../data/upstream/controls/mut/*.lean original/
cd original
run_one() {
    local rc=0
    timeout 160 "$lean" -j1 "$1" > "$1.out" 2>&1 || rc=$?
    test "$rc" = 1 || exit 1
    grep -m1 -E ':[0-9]+:[0-9]+: error: (unsolved goals|linarith failed|ring failed)' "$1.out"
}
export -f run_one
printf '%s\n' *.lean | xargs -P 2 -n 1 bash -c 'run_one "$1"' _ | sort > ../../logs/upstream-mutants.log
test "$(wc -l < ../../logs/upstream-mutants.log)" -eq 35
