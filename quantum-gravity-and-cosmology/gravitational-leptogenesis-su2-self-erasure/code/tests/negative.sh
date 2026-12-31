#!/bin/bash
set -euo pipefail
ulimit -c 0
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp -R src "$d/src"
cd "$d/src"
unset GRADUAL
mutate(){
  base=$1; change=$2; name=$3; expected=$4; shift 4
  echo ">>> $name"
  sed "$change" "$base.cpp" > mutant.cpp
  if cmp -s "$base.cpp" mutant.cpp; then exit 31; fi
  diff -U0 "$base.cpp" mutant.cpp || test $? = 1
  bash build.sh mutant
  rc=0
  ./mutant "$@" > trial 2>&1 || rc=$?
  if [[ "$expected" = survives ]]; then
    test "$rc" = 0 && grep -q '^PASS' trial || exit 32
    grep '^u ' trial
    echo "internal checks accepted this mutant"
    python3 - <<'PY'
from flint import arb as b,ctx
import re
ctx.prec=220
v={k:b(x) for k,x in re.findall(r'(\w+) \[(.*?)\]',open('trial').read())}
yp=b(84)/(79*384*b.pi()**2)*544*v['J']/(v['a_sph']**2*v['entropy'])
assert not yp.overlaps(v["Y_bound"])
print("external consistency check REJECT, reported / required",v["Y_bound"]/yp)
PY
  else
    test "$rc" != 0
    grep -F "$expected" trial
    echo "REJECT rc=$rc"
  fi
}
mutate bounds 's/F("0.794")/F("0.790")/' kernel kernel 256
mutate bounds 's/B out= -12\/x/B out= -11\/x/' washout seesaw 256
mutate bounds 's/ts("131.7")/ts("141.7")/' temperature freeze 256
mutate bounds 's/rate("0.858")/rate("0.658")/' rate memory 256
mutate helical 's/f\[Q\]=(-8)\*q/f[Q]=(-7)*q/' curvature constraint 256 42 8 1 1e-6 8
mutate helical 's/force-C\*v\*mag/force+C*v*mag/' coupling constraint 256 42 8 1 1e-6 8
mutate helical 's/kap\*544\*J/kap*272*J/' yield survives 256 42 8 1 1e-6 8
sed -i 's/sum+2\*sg\*k/sum+3*sg*k/' modes.inc
echo ">>> modes integral 2 -> 3"
bash build.sh modes
rc=0
./modes 256 > trial 2>&1 || rc=$?
test "$rc" != 0
cat trial
grep -q 'defect' trial
echo "REJECT rc=$rc"

