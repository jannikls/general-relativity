#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD"
mkdir -p "probes"
cd "probes"
cp ../*.olean ../check.sh .
cat >Live.lean <<'EOF'
import Unified
open Polar Set
example : ∀ r ∈ rows, exactPay r 2255039928 := by decide
example : ∀ r ∈ upperRows, exactPay r 4626351864 := by decide
example : inside rows[1] (1/500) := by norm_num [inside,rows,spin]
example : inside rows[15] (1/20) := by norm_num [inside,rows,spin]
example : ExtFloor (9878/10000) := energyRatio
example : (1:ℝ) ∉ Ioo (0:ℝ) 1 := by norm_num
example : (0:ℝ) ∉ Ioo (0:ℝ) 1 := by norm_num
example : (1/4:ℝ) ∈ caps := Or.inl ⟨by norm_num, by norm_num⟩
example : Real.pi-1/4 ∈ caps := Or.inr ⟨by norm_num, by linarith⟩
example {C : Field} (e : Evidence C) (a : ℝ) (h : a ∈ Ioo (0:ℝ) 1) : 0.000013295 < a^3*C a 0 := (positiveThroughout e a h 0 (Or.inl ⟨by norm_num,by norm_num⟩)).2
EOF
sed -e '3s/928/929/' -e '4s/864/865/' -e '5s/500/501/' -e '6s/1\/20/1\/19/' -e '7s/9878/9999/' -e '8s/Ioo/Ioc/' -e '9s/Ioo/Ico/' -e '10s/1\/4/1\/3/' -e '11s/1\/4/1\/3/' -e '12s/13295/13296/' Live.lean >Alter.lean
bash check.sh Live
if bash check.sh Alter >failures.log 2>&1; then exit 2; fi
grep '^Alter.lean:.*error:' failures.log
for line in {3..12}; do grep -q "^Alter.lean:$line:.*error:" failures.log || exit 3; done
if grep -Ei 'unknown identifier|unexpected token|timeout|heartbeat|panic|failed to synthesize' failures.log; then exit 4; fi
echo '10 independent local rejections'
for mode in sorry admit hidden custom; do
 case "$mode" in
 hidden) echo -e 'set_option warningAsError false\ntheorem cheat : False := by exact sorryAx False false';;
 custom) echo -e 'axiom forged : False\ntheorem cheat : False := forged';;
 *) echo "theorem cheat : False := by $mode";;
 esac >Injection.lean
 echo '#print axioms cheat' >>Injection.lean
 if bash check.sh Injection; then echo "$mode ACCEPTED"; exit 7; else echo "$mode REJECTED"; true; fi
done
