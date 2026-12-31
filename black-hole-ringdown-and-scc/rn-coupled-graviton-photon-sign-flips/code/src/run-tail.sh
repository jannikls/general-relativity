#!/bin/sh
set -eu
if [ "$(uname)" = Darwin ]; then
  c++ -std=c++17 -O3 -I/opt/homebrew/include -L/opt/homebrew/lib tail.cpp -lflint -o tail
else
  ulimit -v 1600000
  g++ -std=c++17 -O3 tail.cpp -lflint -o tail
fi
printf 'Q\tN\tbits\tbarrier_c\tbarrier_rate\tlow_growth\tmin_high_rate\tlow\tmiddle\thigh\tangular\tF\tUV\n'
for p in 256 512; do
  while read -r q n; do ./tail "$q" "$n" "$p"; done < charges.txt
done
