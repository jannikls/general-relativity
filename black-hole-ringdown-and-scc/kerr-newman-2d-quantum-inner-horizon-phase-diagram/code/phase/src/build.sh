set -eu
g++ -std=c++17 -O3 -march=native -fno-strict-aliasing -ffp-contract=off -fno-math-errno sepq.cpp -o sep
g++ -std=c++17 -O3 -march=native -fno-strict-aliasing -ffp-contract=off -fno-math-errno coupr.cpp -o coup
g++ -std=c++17 -O3 -march=native -fno-strict-aliasing -ffp-contract=off -fno-math-errno -DDBL coupr.cpp -o fast
