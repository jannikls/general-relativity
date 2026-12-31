set -eu
date -u >&2
g++ -std=gnu++17 -O3 checks/reciprocal.cpp -lquadmath -o calc
ulimit -v 122000
awk '{print $1,$2,$3,$6}' data/*/0*.log >all
for n in 32 64; do
 mkdir run$n
 split -l 9 all run$n/grid
 ls run$n/grid* | xargs -P 14 -n1 sh -ec './calc '"$n"' <"$1" >"$1.val"' sh
 cat run$n/*.val
 date -u >&2
done
