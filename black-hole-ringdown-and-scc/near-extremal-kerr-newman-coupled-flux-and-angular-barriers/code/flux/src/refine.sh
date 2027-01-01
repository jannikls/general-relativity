#!/bin/bash
set -eu
export SAFE=.25 NT=62 DETAIL=1
for args in ".002 L.69" ".01 L.73" ".005 1.07" ".02 L.69"; do
  time ./sum $args 4 3 8 6 .75 3
done
for args in ".002 L.69" ".01 L.73"; do
  time ./sum $args 3 2 11 6 .6 3
done
