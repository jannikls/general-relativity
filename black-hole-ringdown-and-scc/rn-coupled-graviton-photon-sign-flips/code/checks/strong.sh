set -eu
date -u >&2
cd src
# more precision for 256-bit rows, 16 extra Taylor orders, larger interpolation guard
sed -e 's/?86:42/?104:68/' -e 's/T.str(23)/T.str(36)/' panels.cpp >strong.cpp
g++ -std=c++17 -O3 strong.cpp -lflint -o panel
ulimit -v 158000
mkdir r
awk 'FNR==1 {j=$6; a=150; if($1=="0.96")a=144; if($1=="0.992")a=120; if($1~/^0.938/)a=152; if($1~/^0.987/)a=128; if($1~/^0.965/)a=154; m=($1=="0.992"?10:$1~/^0.987/?11:$1~/^0.938/?13:12); print $1,$2,$3,512,a+16,112,".0009765625",j,m}' ../data/*/0*.log >jobs
sort -n -k2,2 jobs | xargs -n9 -P 13 sh -ec './panel "$@" >r/"$1-$2-$3"' sh
cat r/*
date -u >&2
