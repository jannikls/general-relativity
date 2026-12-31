#!/bin/bash
source src/env.sh
if [[ $1 != arm ]];then ulimit -v 570000;fi
pay(){
 (cd result/$1
 export BITS=$1
 "$py" ../../src/exc.py 0 1 .55 5 42 16 .006 > excA0.txt
 "$py" ../../src/exc.py 0 1 5 12.43468 46 16 .0025 > excB0.txt
 date -u
 time "$py" ../../src/negative.py >negative.txt
 test "$(wc -l <negative.txt)" -eq 65
 echo "finished $1"; date -u)
}
pay 256 & pid=$!
pay 512
wait "$pid"
echo NEGATIVE_OK
