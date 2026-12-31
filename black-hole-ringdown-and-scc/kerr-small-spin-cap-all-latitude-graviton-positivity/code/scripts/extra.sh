#!/bin/bash
source scripts/host.sh
"${hash[@]}" src/{k2.cpp,ellipses.hpp,realnode.hpp,farm.cpp,overlap.cpp,tail.cpp,ellipse.cpp,sector.inc,tailK.cpp} src2/budget.hpp scripts/extra.sh >out/extra.inputs
if [[ "$1" != alphaBox ]];then build src/k2.cpp -o k2;fi
for op in farm overlap tail ellipse tailK; do build "src/$op.cpp" -o "$op";done
for b in 256 512;do
 if [[ "$1" != alphaBox || $b != 256 ]];then run k2 0 20;fi
 test "$(grep -c ' PASS$' out/$b.k2)" = 20
 run tailK; run ellipse; run tail 10
 label=.9 run farm 9; label=.20 run farm 20
 label=.0 run overlap 60 0; label=.1 run overlap 240 1
done
echo COMPLETE
