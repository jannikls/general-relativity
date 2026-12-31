set -eu
g++ -std=c++17 -O3 -ffp-contract=off -pthread finite_control.cpp -o check
./check <<'IN'
df .9 0 7 0 16
rn .9 0 7 0 16
rn .9 0 8 0 20
df .9 0 8 0 20
pole 0 .861966 8 0 14
pole 0 .861974 8 0 14
pole .2 .844 7 0 12
pole .2 .8445 7 0 12
pole .4 .7881 7 0 12
pole .4 .7886 7 0 12
pole .6 .683 7 0 12
pole .6 .68346 7 0 12
pole .8 .4931 7 0 12
pole .8 .4935 7 0 12
pole .9 .3204 7 0 12
pole .9 .3208 7 0 12
pole .95 .1566 7 0 12
pole .95 .157 7 0 12
pole .96 .0908 7 0 12
pole .96 .0911 7 0 12
pole .965019 0 8 0 14
pole .965022 0 8 0 14
eq .965 .25915 6 4 16
eq .965 .2593 6 4 16
eq .98 .1975 6 4 16
eq .98 .1980 6 4 16
eq .992 .1255 6 4 16
eq .992 .1260 6 4 16
pole .98 .1980 7 0 16
eq .98 .1989 5 3 16
eq .965 .262 6 4 16
IN
