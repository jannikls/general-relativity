set -eu
export TMPDIR="$PWD"
# Same quadrature partition and angular prescription, independent contraction per incident column.
sed '/^int main/,$d' coupr.cpp > cross.cpp
sed '1d; /^int main/,$d' survey.cpp >> cross.cpp
echo 'int main(int c,char**v){std::string cmd=c>=2?v[1]:""; if(c<8)return 2;' >> cross.cpp
sed -n '/if(cmd=="full")/,$p' coupr.cpp | sed -e 's/Sys<C>S(a,Q,jb\[q\].m,.*$/auto trial=at(a,Q,jb[q].m,jb[q].hi,jb[q].w,1);/' -e 's/E.real()\*jb/trial.horizon*jb/' >> cross.cpp
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-strict-aliasing cross.cpp -o cross
for q in .03 .05; do
 ADAPT=5 FINE=1.8 V=1 ./cross full .99 $q 4 5 5 2 5 7
done
