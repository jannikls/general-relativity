#!/bin/bash
# Compare one installation with its archived output. Run in a disposable build directory.
set -euo pipefail
cd "$(dirname "$0")"/..
case "${1:-}" in arm64|x86a|x86b) ref="$PWD/results/$1";; *) echo 'choose arm64, x86a or x86b'; exit 2;; esac
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp src/{*.cpp,*.hpp,*.inc,build.sh} "$d/"
cd "$d"
export TMPDIR="$PWD"
if [ "$(uname)" = Linux ]; then ulimit -v 1200000; fi
unset TRACE GRADUAL
for f in bounds helical modes;do bash build.sh "$f"; done
replay(){
  f=$1; shift
  "$@" > "$f"
  cmp "$f" "$ref/$f"
  echo "byte match $f"
}
for p in 256 512;do
 replay bounds-$p.txt ./bounds "$p"
 replay helical-$p.txt ./helical "$p" 42 8 1 1e-6 0
 GRADUAL=1 replay decay-$p.txt ./helical "$p" 50 10 1 1e-6 0
 replay modes-$p.txt ./modes "$p"
done
replay large-512.txt ./helical 512 46 9 1 1e-3 0

