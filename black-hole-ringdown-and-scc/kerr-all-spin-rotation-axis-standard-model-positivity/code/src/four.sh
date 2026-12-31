#!/bin/bash
source src/env.sh
if [[ $1 != arm ]];then ulimit -v 570000;fi
pay(){
 (cd result/$1
 export BITS=$1
 time "$py" ../../src/charges.py >charges.txt
 test "$(wc -l <charges.txt)" -eq 170
 echo "finished $1"; date -u)
}
pay 256 & pid=$!
pay 512
wait "$pid"
echo FOUR_OK
