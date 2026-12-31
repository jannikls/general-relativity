#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
host=$1
project=$2
[[ "$host" =~ ^[a-zA-Z0-9][a-zA-Z0-9_.@-]*$ ]]
[[ "$project" =~ ^[a-zA-Z0-9_/.-]+$ ]]
ssh "$host" "cd $project && "'set -eu
d=$(mktemp -d /tmp/weyllean.XXXXXXXX)
trap "rm -rf -- $d && test ! -e $d" EXIT
export PATH="$HOME/.elan/bin:$PATH"
export TMPDIR="$d"
lean --version | grep -F "4.37.1,"
export ELAN_TOOLCHAIN=$(cat lean-toolchain)
export LEAN_PATH=$(printf "%s:" "$PWD"/.lake/packages/*/.lake/build/lib/lean "$PWD"/.lake/build/lib/lean)
cat >"$d/Checks.lean"
cd "$d"
grep "^theorem " Checks.lean | while read -r _ n rest; do echo "#print axioms WDC.$n"; done >>Checks.lean
lean -j4 Checks.lean >ok || { cat ok; exit 1; }
cat ok
if grep -Eq "sorry|admit|^axiom " Checks.lean || grep -q sorryAx ok; then exit 4; fi
test "$(grep -c "^theorem " Checks.lean)" -eq 49
test "$(grep -Fc "depends on axioms: [propext, Classical.choice, Quot.sound]" ok)" -eq 49
test "$(grep "^theorem " Checks.lean | cut -d" " -f2 | sort -u | wc -l)" -eq 49
echo count $(grep -c "^theorem " Checks.lean)
# Make independent live mutant declarations in a single Lean invocation.
awk "/^theorem .* := by .*ring$/ && n<18 {n++; sub(/ := by /,\" + 1 := by \"); print NR > \"lines\"} {print} END{if(n!=18) exit 2}" Checks.lean >Mut.lean
if lean -j4 Mut.lean >fail 2>&1; then exit 3; fi
while read -r n; do grep -m1 "^Mut\.lean:$n:.*error: unsolved goals" fail; done <lines
echo "all $(wc -l <lines) mutants rejected"
awk "/^theorem .* := by .*ring$/ {n++; sub(/ := by /,\" - 7 := by \"); print NR > \"more\"} {print} END{if(n!=32) exit 2}" Checks.lean >Extra.lean
if lean -j4 Extra.lean >fail2 2>&1; then exit 3; fi
while read -r n; do grep -m1 "^Extra\.lean:$n:.*error: unsolved goals" fail2; done <more
echo "all $(wc -l <more) additional mutants rejected"
' <Checks.lean
