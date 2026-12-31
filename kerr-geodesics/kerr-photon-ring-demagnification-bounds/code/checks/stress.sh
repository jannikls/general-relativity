#!/bin/bash
set -euo pipefail
build_test() {
    c++ -std=c++17 -pthread -O2 run.cpp -o check -lflint -lmpfr -lgmp
}
reject_test() {
    if ./check 256 >test.log 2>&1; then echo "SURVIVED $1"; exit 1; fi
    grep "^REJECT $1" test.log
}
cp seeds.tsv orig
cp run.cpp base.cpp
sed -i 's/".0000024"/".0000001"/' run.cpp
build_test
sed '70s/^4.909/4.910/' orig >seeds.tsv
reject_test "finite root"
sed '53s/^1/8/' orig >seeds.tsv
head -n53 seeds.tsv | tail -n1
reject_test "twin contraction"
cp orig seeds.tsv
reject_test "continuum ceiling"
cp base.cpp run.cpp
# Weaken both signals without reversing either sign. Can the C++ driver tell?
sed -i 's/B delta=pi()+2\*root(b)/B delta=pi()+root(b)/;s/B tau=2\*bc\*ell/B tau=B("1.99")*bc*ell/' static.hpp
grep -E 'B delta=pi|B tau=B' static.hpp
build_test
./check 256 >bad.tsv
python3 -B - <<'PY'
from fractions import Fraction as Q
import csv
published={k:(Q(l),Q(h)) for k,l,h in list(csv.reader(open('../data/bounds.tsv'),delimiter='\t'))[1:]}
fail=[]
for line in open('bad.tsv'):
    k,v=line.strip().split('\t')
    m,e=map(Q,v[1:-1].split(' +/- ')) if v.startswith('[') else (Q(v),0)
    l,h=published[k]
    if m+e<l or m-e>h: fail.append(k)
assert set(fail)=={'twin/KerrDelta','twin/KerrTau','twin/sigmaDelta','twin/sigmaTau'}
print('Mutant passes sign-only driver but REJECTED by independent comparison:',fail)
PY
echo PASS
