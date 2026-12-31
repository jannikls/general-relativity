#!/bin/bash
source src/env.sh
for b in 256 512;do
 (cd result/$b
  export BITS=$b
  for s in 1 2;do
   "$py" ../../src/levels.py $s >l$s.txt & p=$!
   "$py" ../../src/levels.py -$s >l-$s.txt
   wait "$p"
   date -u;wc -l l*$s.txt
  done)
done
echo LEVELS_OK
