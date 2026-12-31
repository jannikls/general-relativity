set -eu

for lm in 7 8 9;do
for q in .03 .05;do
ADAPT=5 FINE=1.8 V=1 ./coup full .99 $q 4 5 5 2 5 $lm
done
done
