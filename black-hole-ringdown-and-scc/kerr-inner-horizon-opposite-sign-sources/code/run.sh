#!/bin/bash
set -euo pipefail
platform=$1
mkdir -p logs
run() {
  label=$1
  shift
  bash src/build.sh "$platform" "$@" > "logs/$label-$platform.log"
}
run fine fine 4 0.94921177946 0.94921177955
run integral-800 integral 800 4
run spins spins 4 800 940 960 900 990 949 950
run soft soft
run slope slope 4
run guard guard 4
run monoreplay monoreplay
if [[ $platform != darwin ]]; then
 run nodes-left fine 4 0.949211779496 0.949211779478 0.949211779445 0.949211779433 0.949211779425 0.949211779421
 run nodes-right fine 4 0.949211779514 0.949211779532 0.949211779565 0.949211779577 0.949211779585 0.949211779589
 run ties fine 4 0.9492117795055 0.9492117795065
 if [[ $platform = linux-B ]]; then
    sed '/^BEGIN 512 /,$ d' logs/nodes-right-linux-B.log >logs/nodes-right-linux-B-256.log
 fi
fi
