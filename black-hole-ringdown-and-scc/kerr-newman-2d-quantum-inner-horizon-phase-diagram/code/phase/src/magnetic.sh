set -eu
export TMPDIR="$PWD"
sed '/all.total+=part.total/i\
   std::cout<<std::setprecision(11)<<Q<<" "<<maxL<<" "<<digits<<" "<<m<<" "<<part.total<<" "<<part.horizon<<std::endl;
' short.cpp > mag.cpp
c++ -std=c++17 -DDBL -O3 -ffp-contract=off -fno-strict-aliasing mag.cpp -o mag
{
for cap in 9 10 11 12;do
for q in .03 .05; do echo ".99 $q 2 7 7 $cap 1 50"; done; done
} |xargs -P 4 -n8 ./mag
