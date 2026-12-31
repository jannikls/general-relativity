set -eu
export OPENBLAS_NUM_THREADS=1
py=python3
uname -sm
$py -B -c "import flint;print(flint.__version__)"
{
for pairs in 'df .9 0 6 8 76 0' 'rn .9 0 6 8 76 0' 'pole 0 .8618 7 9 76 0' 'pole 0 .8621 7 9 76 0' 'pole .965 0 6 9 76 0' 'pole .96504 0 6 9 76 0' 'eq .98 .196 4 7 76 3' 'eq .98 .1989 4 7 76 3' 'eq .965 .259 4 7 76 3' 'eq .965 .262 4 7 76 3' 'eq .95 .307 5 7 76 3' 'eq .95 .3076 5 7 76 3'; do
 for b in 256 512; do echo "$b $pairs";done
done
for pairs in '.8 .4931 .4935' '.95 .1566 .157' '.96 .0908 .0911' '.9 .3204 .3208' '.6 .683 .68346' '.4 .7881 .7886' '.2 .844 .8445'; do
 set -- $pairs
 for b in 256 512; do for a in "$2" "$3"; do echo "$b pole $1 $a 7 8 76 0"; done; done
done
} | xargs -P "$1" -n8 "$py" -B balls.py
