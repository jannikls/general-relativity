#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
args=()
if [[ $(uname -s) == Darwin ]]; then args=(-I/opt/homebrew/include -L/opt/homebrew/lib); fi
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
c++ --version
for mode in release sanitize; do
 flags=(-O3 -DNDEBUG)
 if [[ $mode == sanitize ]]; then flags=(-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer); fi
 echo "$mode ${flags[*]}"
 for name in cover gaps exact compare; do
   c++ -std=c++17 -pthread "${flags[@]}" "$name.cpp" "${args[@]}" -lflint -lmpfr -lgmp -o run
   for bits in 256 512; do
     ./run "$bits" >"$name$bits.$mode"
     grep -E 'Leading|PASS|RN c=9|ray gap' "$name$bits.$mode" || test "$name" = compare
     if [[ $mode == sanitize ]]; then cmp "$name$bits.release" "$name$bits.sanitize"; fi
   done
 done
 cmp compare256.$mode compare512.$mode
 echo "$mode all four programs passed"
done
sed 's/f==0 \&\&/f==1 \&\&/' cover.cpp >broken.cpp
c++ -std=c++17 -O3 -DNDEBUG -pthread broken.cpp "${args[@]}" -lflint -lmpfr -lgmp -o broken
if ./broken 256 >broken.log 2>&1; then exit 3; fi
grep 'cover incomplete' broken.log
echo 'PASS -DNDEBUG still rejects damaged cover check'
