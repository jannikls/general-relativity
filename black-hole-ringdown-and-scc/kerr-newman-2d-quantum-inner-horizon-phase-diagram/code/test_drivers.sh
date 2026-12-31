#!/bin/bash
set -euo pipefail
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
cp phase/src/{coupr,sepq,incoming,survey}.cpp phase/src/portable.sh cone/src/{axis,nu}.cpp "$out"
cd "$out"
bash portable.sh
for f in coupr sepq incoming survey axis nu; do
 flags=''; if [[ $f == survey ]]; then flags=-DDBL;fi
 g++ -std=c++17 -O3 -Werror=return-type -ffp-contract=off -fno-strict-aliasing -DNDEBUG $flags "$f.cpp" -o "$f"
 rc=0; "./$f" || rc=$?; echo "$f no args $rc"; test "$rc" = 2
 case $f in
   coupr) args='mode .9 2 1 4';;
   sepq) args='1 0 .90 1e-8 18 1 0';;
   incoming) args='.992 .0009 .000003 2 5';;
   survey) args='.16 .98 1 3 2 4 1 10';;
   axis) args='.9 6 12 60';;
   nu) args='g .00001 1';;
 esac
 ./"$f" $args > "$out/$f-release.log"
done
for args in 't .1 .1 17 10' 't .1 .1 5 65' 'a .1 .1 5 7 .3'; do
 rc=0; ./nu $args || rc=$?; echo "nu $args $rc";test "$rc" = 2
done
# Exercise the nonfinite guard with an artificial mode value.
sed 's/R E=Emode(g,s,m,w,Qe);/R E=NAN;/' sepq.cpp > bad.cpp
g++ -std=c++17 -DNDEBUG bad.cpp -o bad
rc=0; ./bad 0 .5 .5 1e-8 4 1 0 || rc=$?
echo "bad mode $rc"; test "$rc" = 2
