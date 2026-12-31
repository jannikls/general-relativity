#!/bin/bash
set -euo pipefail
q=.
stream(){
 if [[ $1 == fine ]]; then
 sed -e '/^#pragma once/d' -e '/^#include "/d' "$q"/{balls,angular,radial,jobs,bands,vertical,growth,angpoly,ceiling}.hpp src/{a,b}.inc
 python3 -B src/refine.py
 else
 sed -e '/^#pragma once/d' -e '/^#include "/d' "$q"/{balls,angular,radial,jobs,bands,vertical,growth,angpoly,ceiling}.hpp src/*.inc "src/$1.cpp"
 fi
}
platform=$1
name=$2
shift 2
case "$name" in integral|spins|soft|fine|slope|guard|monoreplay) ;; *) exit 2;; esac
flags=()
case "$platform" in
darwin)
  test "$(uname -sm)" = "Darwin arm64"
  for pkg in flint gmp mpfr; do
    base="/opt/homebrew/opt/$pkg"
    flags+=("-I$base/include" "-L$base/lib")
  done
  echo "$platform $(uname -sm)"
  ;;
linux-A|linux-B)
  cap=1800000
  if [[ $name == guard || $name == monoreplay ]]; then cap=700000; fi
  ulimit -v "$cap"
  echo "$platform"
  echo "$(uname -sm) virtual_limit_KiB=$(ulimit -v)"
  ;;
*) exit 2;;
esac
w=$(mktemp -d)
trap 'rm -rf -- "$w"' EXIT
export TMPDIR="$w"
stream "$name" | clang++ -std=c++17 -O3 "${flags[@]}" -x c++ - -lflint -lmpfr -lgmp -o "$w/check"
if [[ $platform = darwin ]]; then "$w/check" "$@"
else /usr/bin/time -f 'maxrss_kib=%M' "$w/check" "$@" 2>&1
fi
