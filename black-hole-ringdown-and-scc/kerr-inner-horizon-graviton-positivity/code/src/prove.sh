#!/bin/bash
# Execute in an extracted working copy with an existing Mathlib installation.
set -euo pipefail
mkdir -p logs
root=$PWD
d=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$d"' EXIT
cp lean/*.lean controls/Review.lean src/{formal.sh,third.sh,mutate.py} "$d/"
cd "$d"
bash formal.sh Finite Cover Numbers Merger Half Joined Endpoint LocalBounds Middle Frequency Previous >"$root/logs/base.log" 2>&1
bash formal.sh Barrier >"$root/logs/barrier.log" 2>&1
bash formal.sh Comparison >"$root/logs/comparison.log" 2>&1
bash formal.sh Bridge >"$root/logs/lean.log" 2>&1
bash third.sh Third >"$root/logs/third.log" 2>&1
export TMPDIR="$PWD" PATH=$HOME/.elan/bin:$PATH ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$PWD:$(cd "$MATHLIB_DIR"; lake env printenv LEAN_PATH)"
exec >"$root/logs/declarations.log" 2>&1
lean -DwarningAsError=true Review.lean
reject(){
  sed "$2" "$1.lean" >"$3.lean"
  ! cmp -s "$1.lean" "$3.lean" || exit 3
  sha256sum "$3.lean"
  rc=0; lean "$3.lean" >err 2>&1 || rc=$?
  cat err
  test "$rc" = 1
  grep -qE "^$3.lean:[0-9]+:[0-9]+: error:" err
  if grep -Ei 'heartbeat|unknown (identifier|module)|timeout|unexpected token|out of memory|stack overflow' err;then exit 4;fi
  echo "LIVE REJECT $3"
}
reject Third 's/1\.867073 ≤/1.867074 ≤/' HigherThird
reject Third 's/rows\[2\]/rows[1]/' WrongRow
reject Third 's/tiles 1867073/tiles 1867074/' TileTooHigh
reject Third 's/3675\/11117/3675\/11117 - 1\/10^40/' Hairline
reject Review 's/236,226/237,226/' ZoneMismatch
reject Bridge 's/135\/377:ℝ) 1 =/135\/377 + 1\/10^40:ℝ) 1 =/' MicroscopicSeam
date -u
