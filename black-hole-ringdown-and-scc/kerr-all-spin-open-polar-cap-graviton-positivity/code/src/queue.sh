#!/bin/bash
set -euo pipefail
worker(){
 local p=$1
 until [ "$(wc -l <results/$2$p.log)" -ge "$3" ]; do sleep 8; done
 bash src/cross.sh "$p" >results/cross$p.log 2>&1
}
worker 256 "$@" &
first=$!
worker 512 "$@"
wait "$first"
