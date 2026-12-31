set -eu
{
for row in 'eq .98 .1987 5 9 90 3' 'pole 0 .861966 8 10 84 0' 'pole 0 .861974 8 10 84 0' 'pole .965019 0 7 11 84 0' 'pole .965022 0 7 11 84 0';do
 for n in 256 512;do echo "$n $row";done
done
} | xargs -P "$1" -n8 "$2" -B balls.py
