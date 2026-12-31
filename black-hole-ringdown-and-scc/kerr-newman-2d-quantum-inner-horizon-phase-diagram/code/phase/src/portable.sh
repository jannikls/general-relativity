set -eu
sed '/^int main/,$d; s/if(mx<1e-19)/if(n>=6\&\&mx<1e-19)/' coupr.cpp > radial.hpp
sed '/#define main/d; /#undef main/d; s/coupr.cpp/radial.hpp/; s/int pad=a==0?0:1;/int pad=1;/' incoming.cpp > ports.cpp
c++ -std=c++17 -O3 -ffp-contract=off -fno-strict-aliasing -DDBL ports.cpp -o ports
