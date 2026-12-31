#!/bin/bash
set -euo pipefail
mkdir san; cd san
cp -R ../patched/src .
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
clang++ --version
for f in gain gends small wray extra ray matter weyl; do
 echo "clang++ -O1 -DNDEBUG -std=c++17 -fsanitize=address,undefined -fno-omit-frame-pointer $f"; date -u
 clang++ -O1 -g -DNDEBUG -std=c++17 -fsanitize=address,undefined -fno-omit-frame-pointer -pthread src/$f.cpp -lflint -lmpfr -lgmp -o "$f"
 for b in 256 512;do
   d=../patched/logs/linuxB/$b
   case $f in
   gain) awk 'NR%154==1||NR%154==0||NR%154==119||NR%154==73||NR%154==118' "$d/jobs.txt" >subset
   ./gain $b 2 <subset >g
   awk 'NR%154==1||NR%154==0||NR%154==119||NR%154==73||NR%154==118' "$d/gain.txt" >ref
   cmp ref g; wc -l g;;
   gends) ./gends $b;;
   *) ./$f $b 2 10 >test; cmp test "$d/$f.txt"; wc -l test;;
   esac
   echo "$f $b passed"
 done
done
