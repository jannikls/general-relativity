#!/usr/bin/env bash
set -euo pipefail
mkdir -p results
o=$PWD/results
export PATH="$HOME/.elan/bin:$PATH"
tool=+leanprover/lean4:v4.37.1
lean "$tool" --version | tee "$o/version.log"
grep -q 'version 4.37.1,' "$o/version.log"
test -n "$MATHLIB_PROJECT"
git -C "$MATHLIB_PROJECT"/.lake/packages/mathlib rev-parse HEAD
(cd multipoles/lean; bash check.sh; cmp Mutants.lean ../fixture
 cp mutants.log "$o/scalar-negatives.log"; cp outcomes.log review.log map.txt "$o/")
(cd tides/lean
 bash check.sh Cert.lean > "$o/Cert.log" 2>&1
 bash check.sh Audit.lean > "$o/Audit.log" 2>&1
 ret=0; bash check.sh Mutations.lean > "$o/Mutations.log" 2>&1 || ret=$?
 test "$ret" = 1)
(cd lift; bash lean/verify.sh > log-audit 2>&1; cp log-audit "$o/lift-verification.log"; cp log/{Spin,Numbers,Mutants}.log "$o/")
export LEAN_PATH="$(cd "$MATHLIB_PROJECT" && lake env printenv LEAN_PATH):$PWD"
files=(multipoles/lean/Crown tides/lean/Cert lift/lean/Spin lift/lean/Numbers)
for src in "${files[@]}"; do
 name=${src##*/}
 cp "$src.lean" "$name.lean"
 if grep -En '\b(sorry|admit|axiom|unsafe|partial|native_decide|implemented_by)\b' "$name.lean"; then exit 1; fi
 lean "$tool" -j4 -o "$name.olean" "$name.lean" > "$o/compiler-$name.log" 2>&1
 echo "import $name" >> Merge.lean
done
awk '/^theorem /{print "#print axioms Crown."$2}' Crown.lean >> Merge.lean
awk '/^theorem /{print "#print axioms Cert."$2}' Cert.lean >> Merge.lean
grep -h '^#print axioms' Spin.lean Numbers.lean >> Merge.lean
test "$(sort -u Merge.lean | wc -l)" = 348
lean "$tool" -j4 Merge.lean > "$o/combined.log" 2>&1
test "$(wc -l < "$o/combined.log")" = 344
if grep -vE "^'.+' (does not depend on any axioms|depends on axioms: \[(propext|Classical\.choice|Quot\.sound)(, (propext|Classical\.choice|Quot\.sound))*\])$" "$o/combined.log"; then exit 1; fi
echo '344 unique combined checks passed'
# New changed propositions, independent of bundled mutation generators.
head -4 Merge.lean > Challenge.lean
cat >> Challenge.lean <<'END'
example : Crown.response 2 4 1 = 16 := by norm_num [Crown.explicitTail]
example : Crown.disc 1 0 = 4 := by norm_num [Crown.disc]
example : Cert.el 25 1600 1780 3 = 5476/2 := by norm_num [Cert.ex_el]
example : Cert.phase (Cert.energy (1/4)) (Cert.flux (1/4)) = -836 := by norm_num [Cert.total_phase]
example : 4-2*Real.sqrt 3 < 535898/1000000 := by nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
example : Checks.love (-13488/25) = 0 := by norm_num [Checks.love]
END
cp Challenge.lean Merge.lean "$o/"
ret=0; lean "$tool" -j4 Challenge.lean > "$o/Challenge.log" 2>&1 || ret=$?
test "$ret" = 1
for i in {5..10}; do grep "^Challenge.lean:$i:.*error:" "$o/Challenge.log"; done
if grep -Ei 'unknown identifier|type mismatch|unexpected token|timeout' "$o/Challenge.log"; then exit 1; fi
echo COMPLETE
