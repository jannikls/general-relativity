set -eu
export PATH="$HOME/.elan/bin:$PATH"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
base=${MATHLIB_PACKAGES:?Provide the full path of a built Lake packages directory}
export LEAN_PATH=.
for f in "$base"/*/.lake/build/lib/lean ; do LEAN_PATH="$LEAN_PATH:$f"; done
lean --version | grep 'version 4.37.1,'
rev=$(git -C "$base/mathlib" rev-parse HEAD)
echo "$rev"
test "$rev" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
