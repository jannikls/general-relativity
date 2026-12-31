#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
host=$1
[[ "$host" =~ ^[a-zA-Z0-9][a-zA-Z0-9_.@-]*$ ]]
work=$(ssh "$host" 'mktemp -d /tmp/weylarb.XXXXXXXX')
[[ $work =~ ^/tmp/weylarb\.[a-zA-Z0-9]+$ ]]
trap 'ssh "$host" "rm -rf -- $work && test ! -e $work" && echo "Arb scratch removed"' EXIT
scp -q pinned.hpp balls.cpp balls.dat rank.dat ../SHA256SUMS "$host:$work/"
ssh "$host" "cd $work && bash -s" <<'JOB'
set -euo pipefail
# Pin every byte. Some matrix changes preserve both the determinant and the tested bracket.
awk '$2 ~ /^src\/(pinned\.hpp|balls\.cpp|balls\.dat|rank\.dat)$/ {sub(/^src\//,"",$2); print $1 "  " $2; n++} END{if(n!=4) exit 1}' SHA256SUMS >inputs
if [ "$(uname)" = Darwin ]; then
  shasum -a 256 -c inputs
else
  sha256sum -c inputs
fi
ulimit -c 0
export TMPDIR="$PWD"
uname -sm
if [ "$(uname)" = Darwin ]; then
  shasum -a 256 balls.cpp balls.dat rank.dat
  clang++ -O1 -std=c++17 -pthread -I/opt/homebrew/include -L/opt/homebrew/lib balls.cpp -o check -lflint -lmpfr -lgmp
  ./check
else
  ulimit -v 1100000
  sha256sum balls.cpp balls.dat rank.dat
  g++ -O1 -std=c++17 -pthread balls.cpp -o check -lflint -lmpfr -lgmp
  ./check
fi
for file in balls.dat rank.dat; do
  mv "$file" "$file.ref"
  for mode in change append; do
    if test "$mode" = change; then
      awk 'NR==1{$3="999"}{print}' "$file.ref" >"$file"
    else
      { cat "$file.ref"; echo 42; } >"$file"
    fi
    if ./check >failure 2>&1; then exit 5; else test "$?" -eq 2; fi
    grep -qx 'input table mismatch' failure
    echo "$file $mode rejected"
  done
  mv "$file.ref" "$file"
done
JOB
