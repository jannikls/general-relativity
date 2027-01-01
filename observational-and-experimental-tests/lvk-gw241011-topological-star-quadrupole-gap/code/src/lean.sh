#!/usr/bin/env bash
set -euo pipefail
: "${MATHLIB_PACKAGES:?Set MATHLIB_PACKAGES to the directory containing the built mathlib checkout and dependencies}"
base=$(cd "$MATHLIB_PACKAGES" && pwd)
work=$(mktemp -d ./proof.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
cp src/Gap.lean src/mutants.txt "$work/"
cd "$work"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1 TMPDIR="$PWD"
export LEAN_PATH="$PWD:$(printf '%s:' "$base"/*/.lake/build/lib/lean)"
git -C "$base/mathlib" rev-parse HEAD | grep -x 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
lean --version | grep 'version 4.37.1,'
sha256sum Gap.lean mutants.txt
if grep -nE '\b(sorry|admit|sorryAx|axiom|unsafe|native_decide)\b' Gap.lean; then exit 1;fi
test ! -f Gap.olean
lean -j4 -o Gap.olean Gap.lean
awk '/^theorem / {print "Cap."$2}' Gap.lean >decl
test "$(sort -u decl | wc -l)" = 79
test "$(wc -l <decl)" = 79
{ echo 'import Gap'; sed 's/^/#print axioms /' decl; } >Inspect.lean
lean -j4 Inspect.lean >proof
cat proof
awk '{print "\047"$1"\047 depends on axioms: [propext, Classical.choice, Quot.sound]"}' decl | sort >wanted
sort proof | diff -u wanted -
test "$(cut -d'|' -f1 mutants.txt | sort -u |wc -l)" = 20
{ cat Gap.lean; echo 'open Cap'; } >All.lean
awk -F'|' '{print "theorem reject_"$1" : "$2" := by norm_num [D, K, mass, j2, shape, bw, bwRatio, Q, psiQ, heat, reduced]"}' mutants.txt >changes
cat changes >>All.lean
check_negative(){
  local name=$1
  if lean -j4 "$name.lean" >err 2>&1;then exit 2;fi
  cat err
  awk '/^theorem reject_/ {print NR,$2}' "$name.lean" >lines
  test "$(grep -c 'error:' err)" = "$(wc -l <lines)"
  test "$(grep -cx '⊢ False' err)" = "$(wc -l <lines)"
  while read -r line label;do
    grep -Eq "^$name.lean:$line:[0-9]+: error: unsolved goals$" err
    echo "REJECT $name $label $line"
  done <lines
}
check_negative All
while read -r thm;do
  name=$(awk '{print $2}' <<<"$thm")
  printf 'import Gap\nopen Cap\n%s\n' "$thm" >"$name.lean"
  check_negative "$name"
done <changes
echo 'PASS 79 exact reports, 20 collective + 20 individual'
