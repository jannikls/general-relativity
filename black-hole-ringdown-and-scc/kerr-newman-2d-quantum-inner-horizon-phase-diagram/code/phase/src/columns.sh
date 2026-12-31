set -eu
ulimit -v 155000
for d in .001 .0001 .00001;do 
 python3 -B column.py 640 $d .8 1 1.5 2 96
done
python3 -B column.py 640 .00001 .8 0 1.5 3 102
