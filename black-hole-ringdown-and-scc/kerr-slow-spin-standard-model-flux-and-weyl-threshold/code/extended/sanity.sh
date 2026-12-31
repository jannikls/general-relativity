#!/bin/bash
set -euo pipefail
g++ --version
export UBSAN_OPTIONS=halt_on_error=1 ASAN_OPTIONS=halt_on_error=1
for options in '-O3 -DNDEBUG' '-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie'; do
 echo "$options"
 g++ -std=c++17 $options checks/extra.cpp -lflint -lmpfr -lgmp -o extra
 for b in 256 512;do ./extra "$b";done
 sed 's/4432/4400/' checks/extra.cpp > negative.cpp
 g++ -std=c++17 $options -Ichecks negative.cpp -lflint -lmpfr -lgmp -o neg
 if ./neg 256 > rejection 2>&1;then exit 2;fi
 grep 'FAILED Fermi maximum' rejection
done
