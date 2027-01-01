set -eu
: "${M:?Set M to the project containing the built Mathlib dependencies}"
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
export LEAN_PATH="$PWD"
for package in "$M"/.lake/packages/*; do
    export LEAN_PATH="$LEAN_PATH:$package/.lake/build/lib/lean"
done
export LEAN_NUM_THREADS=2
lean --version | grep 'version 4.37.1,'
