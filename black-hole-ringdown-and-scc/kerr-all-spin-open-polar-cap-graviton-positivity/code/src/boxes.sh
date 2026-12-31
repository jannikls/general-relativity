#!/bin/bash
set -euo pipefail
# Disjoint partition of indices, same assignment at both precisions.
part=$1
worker(){
 local p=$1
 date -u
 awk -v p="$part" '((NR-1)%10<6?0:((NR-1)%10<8?1:2))==p' data/ltabrows.txt | ./dtab4 "$p" 0 1 .026 0 .025 >results/d$p.txt
 date -u
 awk -v p="$part" '((NR-1)%10<6?0:((NR-1)%10<8?1:2))==p && $1<2000' data/ltabrowsx.txt | CF=22 CW=.085 CP=45 ./dtab4 "$p" 0 1 .002 0 .025 >results/x$p.txt
 date -u
}
worker 256 >results/box256.log 2>&1 &
first=$!
worker 512 >results/box512.log 2>&1
wait "$first"
