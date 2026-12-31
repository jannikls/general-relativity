set -eu
date -u >&2
sed -e '/#include <quadmath.h>/d;s/v1=0/v1(0)/;s/{1,0}/{Z(1),Z(0)}/g' -e 's/using R=__float128;/#include "checks\/mp.hpp"/' -e 's/0.27Q/0.19/' -e 's/,sg,80/,sg,122/' -e 's/52+2/84+2/' -e 's/-1,86/-1,126/' -e 's/\[128\]/[320]/g' -e 's/0.75Q/0.75/g;s/0.5Q/0.5/g' -e 's/quadmath_snprintf(b,sizeof b,"%.31Qe",v)/mpfr_snprintf(b,sizeof b,"%.54Re",v.z)/' checks/reciprocal.cpp >fine.cpp
g++ -std=gnu++17 -O3 fine.cpp -lmpfr -lgmp -o calc
ulimit -v 122000
awk '$6==11 {print $1,$2,$3,$6}' data/*/0*.log >all
mkdir r
split -l 1 all r/grid
ls r/grid* | xargs -P 14 -n1 sh -ec './calc 160 <"$1" >"$1.val"' sh
cat r/*.val
date -u >&2
