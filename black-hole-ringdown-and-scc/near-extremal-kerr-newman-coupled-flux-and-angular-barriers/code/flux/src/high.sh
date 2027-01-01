#!/bin/bash
set -eu
echo 'NT a Q m omega L outer inner ratio-1 unitarity outer_flux inner_flux'
for q in .5 .05; do
 for w in .4 1; do
   for L in 5 7 9 11 13; do
     for NT in 52 76; do
       export NT
       printf '%s ' "$NT"
       ./qr compare .6 "$q" 1 "$w" "$L"
     done
   done
 done
done
