#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" PATH=$HOME/.elan/bin:$PATH ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
math=${MATHLIB_DIR:?Set MATHLIB_DIR to the Mathlib checkout}
export LEAN_PATH="$PWD:$(cd "$math"; lake env printenv LEAN_PATH)"
echo lean-host
date -u
lean --version
test "$(lean --version | cut -d' ' -f3)" = "4.37.1,"
git -C "$math/.lake/packages/mathlib" rev-parse HEAD
sha256sum formal.sh
for f in "$@"; do
 sha256sum "$f.lean"
 lean -DwarningAsError=true -o "$f.olean" "$f.lean"
 sha256sum "$f.olean"
done
if test -f Bridge.olean; then sha256sum mutate.py; python3 -B mutate.py; fi
date -u
