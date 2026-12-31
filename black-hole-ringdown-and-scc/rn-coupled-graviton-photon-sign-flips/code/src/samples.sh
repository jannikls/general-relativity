#!/bin/sh
set -eu
for q in 0.93 0.96 0.992; do
 case "$q" in
  0.93) last=6; stop=12; order=150 ;;
  0.96) last=5; stop=12; order=144 ;;
  0.992) last=5; stop=10; order=120 ;;
 esac
 for l in $(seq 1 "$last"); do
  for t in 1 2; do
   if [ "$t" = 2 ] && [ "$l" = 1 ]; then continue;fi
   start=$l; k=$order; p=512; n=80
   if [ "$q" = 0.96 ]; then
    if [ "$l" = 1 ];then k=138;else n=72;fi
   fi
   if [ "$q" = 0.992 ]; then
    case "$l" in
      1) start=0 ;;
      2|3) if [ "$t" = 2 ];then start=$((2*l-4)); fi ;;
      4) start=3 ;;
      5) p=256;k=104;n=72 ;;
    esac
   fi
   ./panels "$q" "$l" "$t" "$p" "$k" "$n" .0009765625 "$start" "$stop" >raw/$q-$l-$t.log
  done
 done
done
