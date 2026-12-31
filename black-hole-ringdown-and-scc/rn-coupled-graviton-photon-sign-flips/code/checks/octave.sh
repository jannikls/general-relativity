set -eu
date -u >&2
sed -e 's/0.27Q/0.14Q/' -e 's/,sg,80/,sg,118/' -e 's/52+2/83+2/' -e 's/-1,86/-1,124/' -e 's/\[128\]/[320]/g' checks/reciprocal.cpp >fine.cpp
g++ -std=gnu++17 -O3 fine.cpp -lquadmath -o calc
ulimit -v 122000
awk '$6==11 {print $1,$2,$3,$6}' data/*/0*.log >all
for n in 180 264;do
 mkdir r$n
 split -l 2 all r$n/grid
 ls r$n/grid* | xargs -P 14 -n1 sh -ec './calc '"$n"' <"$1" >"$1.val"' sh
 cat r$n/*.val
 date -u >&2
done
