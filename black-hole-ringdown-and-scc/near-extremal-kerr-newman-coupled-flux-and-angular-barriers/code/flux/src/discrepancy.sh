#!/bin/bash
set -eu
echo 'path NT a Q m omega L outer inner ratio-1 form_deviation outer_flux inner_flux'
for Q in .5 .05; do
 for mw in "1 .4" "2 .5" "1 .1" "0 .4" "1 1"; do
   for L in 3 4 5 6 7; do
     for route in original .30 .20; do
       if [ "$route" = original ]; then unset SAFE; export NT=52
       elif [ "$route" = .30 ]; then export SAFE=$route NT=52
       else export SAFE=$route NT=80; fi
       printf '%s %s ' "$route" "$NT"
       ./sum compare .6 "$Q" $mw "$L"
     done
   done
 done
done
