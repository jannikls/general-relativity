#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
cd "$(dirname "$0")"
dir=$(mktemp -d "$PWD"/.build.XXXXXXXX)
trap 'rm -rf "$dir"' EXIT
compiler=${CXX:-clang++}
flags=(-std=c++20 -Wall -Wextra -Werror -I../include)
libs=(-lflint -lmpfr -lgmp)
if [[ -n ${FLINT_PREFIX:-} ]]; then
    flags+=(-isystem "$FLINT_PREFIX/include")
    libs=(-L"$FLINT_PREFIX/lib" "${libs[@]}")
fi
shasum -a 256 tail.cpp ../include/grproof/arb_core.hpp
"$compiler" --version | sed -n 1p
build(){
    local opt=$1
    shift
    echo "build $opt $*"
    "$compiler" "${flags[@]}" "$@" tail.cpp -o "$dir/$opt" "${libs[@]}"
    "$dir/$opt" > "$dir/$opt.log"
    tail -1 "$dir/$opt.log"
    (cd "$dir" && shasum -a 256 "$opt.log")
}
build release -O2
build instrumented -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -ftrapv
cmp "$dir/release.log" "$dir/instrumented.log"
cmp tail.log "$dir/release.log"
echo PASS byte-identical tail records
