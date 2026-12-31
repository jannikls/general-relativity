#!/usr/bin/env bash
set -euo pipefail
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
p=${1:?Supply the absolute path of the Lake packages directory}
test "$(git -C "$p/mathlib" rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
lean --version | grep 'version 4.37.1,'
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp lean/*.lean formal/{Test.lean,Witness.lean,adverse.py} "$d"
cd "$d"
export LEAN_PATH="$PWD"
for a in "$p"/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$a";done
if grep -Enw 'sorry|admit|axiom|sorryAx|native_decide|unsafe|implemented_by' *.lean;then exit 1;fi
for m in Channels Cover Numbers Merger Budget Unified Half Extension Continuum Endpoint Frame CapMatter HalfOpen Finite Joined LocalBounds LowerSpin SmallSpin Bridge;do
 echo BUILD "$m"; lean -j3 -DwarningAsError=true -o "$m.olean" "$m.lean"
done
for m in Bridge SmallSpin; do awk -v m="$m" '/^theorem /{print "#print axioms " m "." $2}' "$m.lean" >> Test.lean; done
lean -j2 -DwarningAsError=true Test.lean | tee axioms
lean -j2 -DwarningAsError=true Witness.lean
echo WITNESSES_VERIFIED
reject(){
 local id=$1 f=$2 old=$3 new=$4 status=0 name="Mut$1.lean"
 local orig changed
 orig=$(<"$f.lean")
 changed=${orig/"$old"/"$new"}
 [[ "$orig" != "$changed" ]] || { echo "missing $old"; exit 1; }
 printf '%s\n' "$changed" > "$name"
 lean -j1 "$name" >"$name.err" 2>&1 || status=$?
 [[ "$status" == 1 ]] && grep -Eq "^Mut$id.lean:[0-9]+:[0-9]+: error:" "$name.err" || { cat "$name.err";exit 1; }
 if grep -Eqi 'unknown module|unknown identifier|timeout|heartbeats|stack overflow|system error|unexpected token|out of memory|interrupted' "$name.err"; then cat "$name.err";exit 1;fi
 echo "REJECTED $id $f [$old] -> [$new]"
 grep -m1 -E "^Mut$id.lean:[0-9]+:[0-9]+: error:" "$name.err"
}
jobcount=0
pids=()
drain(){
 for p in "${pids[@]}";do wait "$p" || { cat *.result; exit 1; };done
 pids=()
}
trial(){
 jobcount=$((jobcount+1))
 reject "$jobcount" "$@" > "$jobcount.result" 2>&1 &
 pids+=("$!")
 if (("${#pids[@]}"==4));then drain;fi
}
trial Bridge '1833891 8000000' '1833892 8000000'
trial Bridge '1030387 7480000' '1030388 7480000'
trial Bridge '2431000, 302451' '2430999, 302451'
trial Bridge '211350, 22597' '211350, 22598'
trial Bridge '3989, 15722' '3989, 15721'
trial Bridge '1.020) :' '1.021) :'
trial Bridge '1.823) :' '1.824) :'
trial Bridge '1.191) :' '1.192) :'
trial Bridge 'p+3*w ≤ c' 'p+2*w ≤ c'
trial Bridge '361/601' '360/601'
trial Bridge 'spin 7480000 = 18700/37469' 'spin 7480000 = 18701/37469'
trial SmallSpin '0.193525005 ≤' '0.193525006 ≤'
trial SmallSpin '0.194200873 ≤' '0.194200874 ≤'
trial SmallSpin '0.00645535 ≤' '0.00645536 ≤'
trial SmallSpin '0.00643669 ≤' '0.00643670 ≤'
trial SmallSpin '1/10^10' '1/10^8'
trial SmallSpin '2*B*v' '3*B*v'
trial SmallSpin '16*Real.exp (-80)' '15*Real.exp (-80)'
drain
for ((i=1;i<=jobcount;i++)); do cat "$i.result";done
echo LIVE_REJECTIONS "$jobcount"
python3 -B adverse.py
