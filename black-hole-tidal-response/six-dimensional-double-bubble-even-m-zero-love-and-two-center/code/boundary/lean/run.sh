set -eu
cd "$(dirname "$0")"
: "${LEAN_PATH:?use lake env or supply the Mathlib search path}"
export LEAN_PATH="$PWD:$LEAN_PATH"
export L=lean
"$L" --version
"$L" -j4 -o "$1.olean" "$1.lean"
