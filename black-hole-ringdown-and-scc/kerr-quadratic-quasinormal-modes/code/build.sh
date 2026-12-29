#!/bin/bash
set -euo pipefail
compiler="${CXX:-c++}"
headers=(-Iinclude)
link=()
if [[ "$(uname -s)" == Darwin ]] && command -v brew >/dev/null; then
    for lib in flint gmp mpfr; do
        prefix=$(brew --prefix "$lib")
        headers+=("-I$prefix/include")
        link+=("-L$prefix/lib")
    done
fi
common=(-std=c++20 -pthread -Wall -Wextra "${headers[@]}" qqnm_cert.cpp "${link[@]}" -lflint -lgmp -lmpfr)
"$compiler" "${common[@]}" -O2 -o release
./release smoke | cmp - arm64.log
if [[ "${1:-}" == paired ]]; then
    "$compiler" "${common[@]}" -O1 -ftrapv -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -o sanitize
    ./sanitize smoke | cmp - arm64.log
fi
