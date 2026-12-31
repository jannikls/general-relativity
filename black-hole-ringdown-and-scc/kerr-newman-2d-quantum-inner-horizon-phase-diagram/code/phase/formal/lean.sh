set -eu
export PATH="$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin:$PATH"
lib=${MATHLIB_HOME:-.}
export LEAN_PATH="$PWD"
for dep in "$lib"/.lake/packages/*/.lake/build/lib/lean "$lib"/.lake/build/lib/lean;do export LEAN_PATH="$LEAN_PATH:$dep";done
lean -j4 "$@"
