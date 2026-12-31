set -eu
export TMPDIR="$PWD"
# Shorter Frobenius radius for complex exponents. Keep enough angular channels at small frequency.
sed 's/?52:42/?85:70/;s/0.38\*std::min/0.16*std::min/g;s/(R)9\/rate/(R)6\/rate/g' radial.hpp > short.hpp
sed 's/radial.hpp/short.hpp/;s/hi=std::max(std::max(3,std::abs(m)+1),hi);/hi=std::min(maxL,std::max(std::max(6,std::abs(m)+3),hi));/' survey.cpp > short.cpp
c++ -std=c++17 -DDBL -O3 -ffp-contract=off -fno-strict-aliasing short.cpp -o short
{
for cap in 7 8 9 10 11; do
 for val in 10 13;do
  for q in .03 .05; do echo ".99 $q 2 7 7 $cap 1 $val"; done
 done
done
} | xargs -n8 -P 4 ./short
