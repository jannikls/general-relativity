#!/bin/bash
set -euo pipefail
cd lean
sha256sum --strict -c ../src/lean.sha256 >/dev/null
export TMPDIR="$PWD" PATH=$HOME/.elan/bin:$PATH ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
math="${MATH_ROOT:?Set MATH_ROOT to a built mathlib project}"
export LEAN_PATH="$PWD"
for p in "$math"/.lake/packages/*/.lake/build/lib/lean;do LEAN_PATH="$LEAN_PATH:$p";done
date -u;lean --version; git -C "$math/.lake/packages/mathlib" rev-parse HEAD
test "$(lean --version | cut -d' ' -f3)" = "4.37.1,"
if [[ $1 == inherited ]]; then
 set -- Channels Cover Numbers Merger Budget Unified Half Extension Continuum Endpoint Frame CapMatter HalfOpen Finite Joined LocalBounds Subdivision SmallSpin Bridge Frequency Window Barrier Comparison BarrierBounds Adaptive AdaptiveBounds RealSum RealTable RealCover Photons PhotonTable PhotonJoin PhotonReserve Chord Panel Ledger Union
fi
for f in "$@"; do
 [[ $f =~ ^[A-Za-z0-9_]+$ ]] && grep -Fqx "$(sha256sum "$f.lean")" ../src/lean.sha256 || exit 1
 sha256sum "$f.lean"
 if grep -En '(^|[^[:alnum:]])(sorry|sorryAx|admit|axiom|native_decide|guard_msgs)([^[:alnum:]]|$)' "$f.lean";then exit 1;fi
 lean -j2 -o "$f.olean" "$f.lean" >"$f.pass" 2>&1 || { cat "$f.pass";exit 1; }
 cat "$f.pass"
 if grep -Eq 'warning:|sorryAx|error:' "$f.pass";then exit 1;fi
done
date -u; echo BUILD_OK
