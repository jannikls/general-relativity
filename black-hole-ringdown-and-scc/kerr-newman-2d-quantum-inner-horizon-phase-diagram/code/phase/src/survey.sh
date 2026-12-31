set -eu
export TMPDIR="$PWD"
c++ -std=c++17 -DDBL -O3 -ffp-contract=off -fno-strict-aliasing survey.cpp -o survey
{
for p in '5 8 1 10' '6 10 1 10' '7 11 2 11'; do
 for row in '.17 .97' '.16 .975' '.16 .98' '.14 .985';do echo "$row 4 7 $p";done
done
for cap in 6 7 8 9 10 11; do
 for val in 9 12;do
  for q in .03 .05; do echo ".99 $q 2 7 7 $cap 1 $val"; done
 done
done
} | xargs -n8 -P 4 ./survey
