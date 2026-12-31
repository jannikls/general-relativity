set -eu
date -u >&2
sed -e 's/0.27Q/0.18Q/' -e 's/,sg,80/,sg,107/' -e 's/52+2/77+2/' -e 's/-1,86/-1,118/' checks/reciprocal.cpp >fine.cpp
g++ -std=gnu++17 -O3 fine.cpp -lquadmath -o calc
ulimit -v 122000
awk '{print $1,$2,$3,$6}' data/*/0*.log >all
mkdir r
split -l 6 all r/grid
ls r/grid* | xargs -P 14 -n1 sh -ec './calc 112 <"$1" >"$1.val"' sh
cat r/*.val
date -u >&2
