#!/usr/bin/env bash
set -eu
# Supply the path of a compatible, already built Mathlib project, or LEAN_PATH.
if [[ -n ${MATHLIB_PROJECT:-} ]]; then
    P=
    for d in "$MATHLIB_PROJECT"/.lake/packages/*/.lake/build/lib/lean "$MATHLIB_PROJECT"/.lake/build/lib/lean; do
        if [[ -d $d ]]; then P=$P:$d; fi
    done
    export LEAN_PATH=${P#:}
fi
L=${LEAN_BIN:-lean}
"$L" --version | grep 'version 4.37.1,'
"$L" -j2 "${1:-Audit.lean}"
