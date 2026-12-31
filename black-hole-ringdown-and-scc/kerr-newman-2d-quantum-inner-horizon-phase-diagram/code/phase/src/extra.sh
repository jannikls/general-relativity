set -eu
{
 for bits in 256 512; do
 for row in 'eq .98 .1987 5 9 90 3' 'eq .98 .1985 5 9 90 3' 'eq .965 .262 6 10 92 4' 'eq .965 .259 6 10 92 4' 'pole 0 .861966 10 13 96 0' 'pole 0 .861974 10 13 96 0' 'pole .965019 0 9 13 96 0' 'pole .965022 0 9 13 96 0' 'df .9 0 8 11 92 0' 'rn .9 0 8 11 92 0'; do echo "$bits $row"; done
 done
} | xargs -P 4 -n8 python3 -B balls.py
