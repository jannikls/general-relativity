set -eu

for n in 10 16; do
 for q in .9384340482 .9878044854 .992 .75 .59760; do
  l=5
  case $q in .75) l=9;; .59760) l=12;; .987*|.992) l=4;; esac
  ./fast sum $q $l $n 6 detail
 done
done
for q in .9878044854 .992 .9384340482; do ./coup sum $q 4 14 6 detail; done
for q in .65 .70 .80 .85 .90 .94 .96 .97 .98 .99 .995 .998 .999; do ./fast sum $q 6 12 6; done
./fast mono .9 2 1 .51 1 .38
./fast mode .9 2 1 4
