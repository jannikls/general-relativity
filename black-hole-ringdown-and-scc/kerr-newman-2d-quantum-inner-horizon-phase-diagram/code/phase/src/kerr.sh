set -eu

for n in 5 7 9 10 11 12; do
 for q in .03 .05; do HI=$n V=1 ./fast full .99 $q 4 6 3 2 5 99; done
done
