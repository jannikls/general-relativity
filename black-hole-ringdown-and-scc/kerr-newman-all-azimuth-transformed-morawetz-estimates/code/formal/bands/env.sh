set -eu
export TMPDIR="$PWD"
export PATH="$HOME/.elan/bin:$PATH"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
root="${MATHLIB_PROJECT:-$HOME/mathlib-project}"
export LEAN_PATH="$PWD"
for p in "$root"/.lake/packages/*; do
 if test -d "$p/.lake/build/lib/lean"; then export LEAN_PATH="$LEAN_PATH:$p/.lake/build/lib/lean"; fi
done
lean --version
git -C "$root/.lake/packages/mathlib" rev-parse HEAD
