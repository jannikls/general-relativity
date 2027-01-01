#!/bin/bash
set -eu
export SAFE=.30
echo 'sum d alpha lambda lmax mmax n tail step count form_deviation average pole equator magic'
for d in .05 .02 .01 .005 .002 .001; do
  for x in L.65 L.69 L.73; do
    ./sum "$d" "$x" 4 3 8 6 .75 4
  done
done
echo 'envelope'
for d in .005 .003 .002 .001 .0005; do
 for x in .85 .915 .98 1.025 1.07; do
   ./sum "$d" "$x" 3 2 9 6 .66 4
 done
done
echo 'cutoffs'
for args in ".002 L.69" ".01 L.73" ".02 L.69" ".005 1.07"; do
 for opts in "3 2 7 5.5 .75" "3 2 10 6 .57" "4 2 8 5.5 .75" "4 3 8 5.5 .75" "4 3 10 6.25 .67"; do
   ./sum $args $opts 4
 done
done
