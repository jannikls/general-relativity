#!/bin/sh
set -eu
cd "$(dirname "$0")"
export ELAN_TOOLCHAIN="$(cat lean-toolchain)" LEAN_NUM_THREADS=2
pkg="${LEAN_PACKAGES:-$PWD/.lake/packages}"
dir=$(mktemp -d "$PWD/kernel.XXXXXXXX")
trap 'rm -rf -- "$dir"' EXIT
export TMPDIR="$dir" LEAN_PATH="$dir"
for dep in "$pkg"/*; do
  if test -d "$dep/.lake/build/lib/lean"; then export LEAN_PATH="$LEAN_PATH:$dep/.lake/build/lib/lean"; fi
done
lean --version
git -C "$pkg/mathlib" rev-parse HEAD
cp Mixmaster.lean "$dir/"
cd "$dir"
sha256sum Mixmaster.lean
lean -j2 -DwarningAsError=true -o Mixmaster.olean Mixmaster.lean
sha256sum Mixmaster.olean
leanchecker --verbose Mixmaster
echo KERNEL_REPLAY_OK
