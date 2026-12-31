#!/bin/bash
set -euo pipefail
worker(){
 local p=$1
 until [ "$(wc -l <results/box$p.log)" -ge 3 ]; do sleep 8; done
 date -u
 ./gaintm4 "$p" 0 1 <data/gain.rows >results/gain$p.txt
 date -u
}
worker 256 >results/ground256.log 2>&1 &
first=$!
worker 512 >results/ground512.log 2>&1
wait "$first"
