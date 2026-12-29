#!/bin/bash
# Live rejection tests. Compile against the local libgrproof and FLINT.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
cd "$(dirname "$0")"
work=$(mktemp -d .controls.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
compiler=${CXX:-clang++}
flags=(-std=c++20 -Wall -Wextra -Werror -I../include)
libs=(-lflint -lmpfr -lgmp)
if [[ -n ${FLINT_PREFIX:-} ]]; then
    flags+=(-isystem "$FLINT_PREFIX/include")
    libs=(-L"$FLINT_PREFIX/lib" "${libs[@]}")
fi
flags+=(-O1 -ftrapv)
"$compiler" --version | sed -n 1p
shasum -a 256 certify.cpp ../include/grproof/arb_core.hpp
"$compiler" "${flags[@]}" certify.cpp "${libs[@]}" -o "$work/base"
read -r m j s a l < <(sed -n '13p' roots.txt)
"$work/base" "$m" "$j" "$s" "$a" "$l" > "$work/control"
grep -q '^PASS$' "$work/control"
echo "PASS reference m=$m j=$j"
reject() {
    local msg=$1
    shift
    if "$@" > "$work/out" 2>"$work/err"; then
        echo "accepted mutation" >&2
        exit 1
    fi
    grep -Fxq "$msg" "$work/err"
    echo "REJECT $msg"
}
reject 'Sturm index' "$work/base" "$m" 0 "$s" "$a" "$l"
reject 'wrong crossing sign' "$work/base" "$m" "$j" -1 "$a" "$l"
reject 'residual' "$work/base" "$m" "$j" "$s" 0.50977121 "$l"
sed 's/out.pair=yp\*p+y\*pp-I\*2\*w\*y\*p\/J(R)/out.pair=yp*p-y*pp/' certify.cpp > "$work/wrong.cpp"
grep -Fq 'out.pair=yp*p-y*pp;' "$work/wrong.cpp"
"$compiler" "${flags[@]}" "$work/wrong.cpp" "${libs[@]}" -o "$work/wrong"
reject 'residual' "$work/wrong" "$m" "$j" "$s" "$a" "$l"
echo 'PASS all four negative controls'
