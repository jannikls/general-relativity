set -eu
export PATH="$HOME/.elan/bin:$PATH"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$PWD"
for lib in "${MATHLIB_PACKAGES:?Set MATHLIB_PACKAGES to the directory containing the built mathlib package}"/*/.lake/build/lib/lean; do
  export LEAN_PATH="$LEAN_PATH:$lib"
done
export TMPDIR="$PWD"
lean --version
