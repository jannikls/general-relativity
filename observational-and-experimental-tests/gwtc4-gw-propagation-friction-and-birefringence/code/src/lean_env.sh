set -eu
export LEAN=${LEAN:-lean}
: "${PKGS:?Set PKGS to the directory of built mathlib dependencies}"
export LEAN_PATH=$(printf '%s:' "$PKGS"/*/.lake/build/lib/lean)
"$LEAN" --version | grep 'version 4.37.1,'
