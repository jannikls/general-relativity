#!/bin/bash
# Run in a disposable copy. The thread budget includes the joining thread.
set -euo pipefail
tag=${1:-linux}
case $tag in
 arm) opts="-I/opt/homebrew/include -L/opt/homebrew/lib"; threads=4 ;;
 limited) ulimit -v 1400000; opts=""; threads=2 ;;
 linux|sanitized) opts=""; threads=4 ;;
 *) exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
flags="-O3 -DNDEBUG"
if test "$tag" = sanitized; then
 flags="-O1 -g1 -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer"
 export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1
fi
build(){ c++ $flags $opts -std=c++17 -pthread "$1.cpp" -lflint -lmpfr -lgmp -o "$2"; }
out="$PWD/output"; mkdir -p "$out"
cd triangle
build cover check
{
 c++ --version | head -1
 echo "$flags"
 for b in 256 512; do
  ./check "$b" "$threads" 0
  shasum -a 256 "tree$b.txt"
  cp "tree$b.txt" "$out/$tag.$b.tree"
 done
 ./check 256 1 1
 ./check 256 1 2
} | tee "$out/$tag.log"
cd ../strip
bash frontier.sh
build check check
build frontier frontier
for b in 256 512; do
 for region in legacy base frontier high; do
    case "$region" in
    high) set -- check high.dat 1 15 ;;
    base) set -- check base.dat 15 100 ;;
    legacy) set -- check base.dat legacy 850 ;;
    frontier) set -- frontier frontier.dat 8 15 ;;
    esac
    f="$out/$tag-$b-$region.log"
    ./"$1" "$b" "$((threads-1))" "$2" "$3" "$4" > "$f"
    head -1 "$f"; tail -1 "$f"
 done
done
