set -eu
export TMPDIR="$PWD"
sed 's/if(mx<1e-19)/if(n>=6\&\&mx<1e-19)/' coupr.cpp > fixed.hpp
sed 's/coupr.cpp/fixed.hpp/;s/int pad=a==0?0:1;/int pad=1;/' incoming.cpp > padded.cpp
g++ -march=native -O3 -fno-strict-aliasing -ffp-contract=off padded.cpp -o padded
for q in .9878044854 .992; do
 for step in .0016 .0009; do ./padded "$q" "$step" .000003 3 10; done
done
./padded .9384340482 .0008 .000003 4 11
