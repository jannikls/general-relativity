#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD" 
flags=""
case "$(uname -s)" in
Darwin) flags="-I/opt/homebrew/include -L/opt/homebrew/lib"; n=3;;
Linux) n=4;;
*) exit 2;;
esac
date -u; uname -sm; echo "workers $n"; c++ --version
for name in rates ratesb tail; do
 c++ -DNDEBUG -O3 -std=c++17 -pthread $flags "$name.cpp" -lflint -lmpfr -lgmp -o "$name"
done
for b in 256 512; do
 mkdir -p "$b"
 for name in tail rates ratesb; do
   echo "$name $b"; date -u
   time ./"$name" "$b" "$n" 10 2>"$b/$name.progress" >"$b/$name.txt"
 done
done
date -u; echo DONE
