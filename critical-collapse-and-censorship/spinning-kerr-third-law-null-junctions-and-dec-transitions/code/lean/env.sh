set -eu
export PATH="$HOME/.elan/bin:$PATH" TMPDIR="$PWD" LEAN_NUM_THREADS=3 LEAN_PATH="$PWD"
lib=${GR_LIB:?Set GR_LIB to the directory containing the built mathlib dependency tree}
for dir in "$lib"/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$dir"; done
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
lean --version | grep 'version 4.37.1'
