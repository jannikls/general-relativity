#!/bin/bash
source scripts/host.sh
mkdir -p jump
build -DJJ=4 -DFINITE src2/jump.cpp -o jump/check
sed 's/if(!(0<b2))return y;/check(0<b2,"frame violation");/' src/ctr.hpp >jump/ctr.hpp
cp src/farmp.cpp jump/
build -Isrc jump/farmp.cpp -o jump/farmp
for b in 256 512;do
 for m in 9 10 11 12 14 17 22 31 55;do
  ./jump/farmp "$b" 2 "$m" 1 >"jump/$b.farmp.$m"
  head -2 "jump/$b.farmp.$m"
 done
 ./jump/check "$b" 2 >"jump/$b.check" || { cat "jump/$b.check"; exit 1; }
 cat "jump/$b.check"
done
