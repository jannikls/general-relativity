# Source on the Lean host. Point PACKAGES to an already built Mathlib tree.
set -eu
: "${PACKAGES:?set PACKAGES to your Mathlib packages directory}"
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
export LEAN_PATH="$PWD"
for dir in "$PACKAGES"/*/.lake/build/lib/lean; do export LEAN_PATH="$LEAN_PATH:$dir"; done
export LEAN_NUM_THREADS=2
lean --version | grep -F 'version 4.37.1,'
