set -eu
export TMPDIR="$PWD"
cp sepq.cpp serial.cpp
c++ -O3 -std=c++17 -ffp-contract=off serial.cpp -o serial
{
for row in '.8325 .4' '.8332 .4'; do for mm in 18 28;do echo "0 $row 1e-6 10 1 $mm";done;done
} | xargs -P 4 -n7 ./serial
