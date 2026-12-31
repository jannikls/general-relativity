set -eu

for opt in fast slow; do
 flag=-DDBL; if [ "$opt" = slow ]; then flag=; fi
 g++ -O3 -march=native -ffp-contract=off -fno-strict-aliasing $flag incoming.cpp -o incoming_$opt
 if [ "$opt" = fast ]; then
 ./incoming_fast .9384340482 .002 .00001 5 10
 ./incoming_fast .75 .002 .00001 7 9
 ./incoming_fast .59759669 .001 .00001 9 10
 ./incoming_fast .97 .17 0 4 9 4 2
 ./incoming_fast .975 .16 0 4 9 4 2
 ./incoming_fast .98 .16 0 4 9 4 2
 ./incoming_fast .985 .14 0 4 9 4 2
 else
 ./incoming_slow .9878044854 .002 .000001 4 12
 ./incoming_slow .992 .002 .000001 4 12
 ./incoming_slow .9384340482 .001 .000001 5 12
 fi
done
