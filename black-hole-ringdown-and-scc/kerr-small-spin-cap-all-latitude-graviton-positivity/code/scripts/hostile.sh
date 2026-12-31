#!/bin/bash
source scripts/host.sh
mkdir -p breaker
for x in matching check_node; do build src/$x.cpp -o "$x"; done
sed 's/if(!(0<b2))return y;/check(0<b2,"frame violation");/' src/ctr.hpp >breaker/ctr.hpp
cp src/fark.cpp breaker/
build -Isrc breaker/fark.cpp -o breaker/strict
for b in 256 512;do
 run matching; run check_node
 (cd breaker; ./strict "$b" 2; cmp ratesK"$b" ../ratesK"$b") >out/$b.strict
 awk 'NR==1 || $1>mx {mx=$1} $1<3030 {low++; if((NR-1)%88>=44)pos++} END{print NR,"rates, below 3030",low,"of which tau>=0",pos+0,"max",mx; if(NR!=11616 || mx>100000 || pos>0)exit 1}' ratesK$b
 echo "PASS stricter frame $b"
done
echo COMPLETE
