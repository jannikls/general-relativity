#!/bin/sh
# Run from the package root in a disposable copy.
set -eu
export TMPDIR="$PWD" CLANG_MODULE_CACHE_PATH="$PWD/modules"
src=src/cert.cpp
sed 's/D Q=p.focus-/D Q=0-p.focus-/' "$src" > wrong.cpp
sed 's/m=integral-4\*root/m=integral-B(4)\/1000-4*root/' "$src" > weak.cpp
trial(){
  want=$1
  shift
  rc=0
  ./test-bin "$@" || rc=$?
  echo "$target args=$* exit=$rc expected=$want"
  test "$rc" = "$want"
}
for mode in standard ndebug; do
  echo "$mode"
  flags=""
  if test "$mode" = ndebug; then flags=-DNDEBUG;fi
  for target in wrong.cpp weak.cpp "$src"; do
    "${CXX:-c++}" -std=c++17 -O3 $flags -pthread ${CPPFLAGS:-} "$target" ${LDFLAGS:-} -lflint -o test-bin
    case "$target" in
      wrong.cpp) trial 1 256 4 16 1 ;;
      weak.cpp) trial 1 256 512 2048 4 ;;
      *) trial 2 256x 1 1 1
         trial 2 256 512x 2048 1
         trial 2 512 512 2048 5
         trial 2 256 512 999999999999999999999999 2
         trial 2 512 512 2048 2x ;;
    esac
  done
done
echo 'PASS interval controls'
