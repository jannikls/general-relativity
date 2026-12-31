#!/bin/sh
set -eu
ulimit -v 142000
for q in 0.93843404816 0.93843404825; do
 for l in $(seq 1 13); do
  for t in 1 2; do
   if [ "$t" = 2 ] && [ "$l" = 1 ]; then continue; fi
   case $l in
    1) j=-2 ;;
    2) j=0 ;;
    3) j=3 ;;
    *) j=$((l+1)) ;;
   esac
   if [ "$j" -gt 10 ];then j=10;fi
   echo "$q $l $t $j"
  done
 done
done | xargs -P 11 -n 4 sh -c './panels "$1" "$2" "$3" 512 152 96 .0009765625 "$4" 13 >raw/$1-$2-$3.log' sh
