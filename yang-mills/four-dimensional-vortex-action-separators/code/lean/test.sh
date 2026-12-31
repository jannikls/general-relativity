#!/bin/bash
set -eu
for f in Separator Algebra Floor Toron; do
 bash lean/check.sh lean/$f.lean > "$f.out" || { cat "$f.out"; exit 1; }
 cat "$f.out"
 if grep -Eq 'sorryAx|warning:|error' "$f.out"; then exit 1; fi
done
bad() {
 f=$1; label=$2; s=$3
 sed "$s" "lean/$f.lean" > "Mutant.lean"
 if cmp -s "lean/$f.lean" "Mutant.lean"; then exit 2; fi
 if bash lean/check.sh Mutant.lean >mut.out 2>&1; then echo "SURVIVED $label"; exit 3; fi
 echo "REJECTED $label"
 grep -m1 'error' mut.out
}
bad Separator remove-twist 's/(hw : ∏ i, w i = -1)/(hw : ∏ i, w i = 1)/g'
bad Separator double-higgs-price 's/2 \* min 1 κ ≤/4 * min 1 κ ≤/'
bad Separator drop-second-cross 's/+ C\*D b B\*D u 1 := by/+ 0 := by/'
bad Separator reduce-beta 's/625000/600000/g'
bad Algebra reverse-core-sign 's/d+(e\*d-d\*e)\*e-e\*(e\*d-d\*e)/d-(e*d-d*e)*e+e*(e*d-d*e)/'
bad Floor double-floor 's/Real.exp (-A\*β) ≤ N/2 * Real.exp (-A*β) ≤ N/'
bad Toron lower-benchmark 's/< 4\*π\^2/< 3*π^2/'
bad Floor erase-quiet-threshold 's/e+3 ≤ (4\/5)/e+0 ≤ (4\/5)/'
