set -eu
sed -e 's/for(int nx:{8,14})/for(int nn:{10,12,14,16,18}) for(int nx:{14})/' -e 's/i<16/i<nn/' -e 's/printf("q=/printf("tail=%d ",nn);printf("q=/' axis.cpp > axis_range.cpp
c++ -O3 -std=c++17 -fno-strict-aliasing axis_range.cpp -o axis_range
./axis_range > axis_range.log
grep "L=6" axis_range.log
