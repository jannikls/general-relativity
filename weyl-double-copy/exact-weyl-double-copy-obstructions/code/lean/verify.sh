#!/bin/bash
set -euo pipefail
if test "$1" != -; then
  export LEAN_PATH=$(printf "%s:" "$1"/.lake/packages/*/.lake/build/lib/lean)
fi
L="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.37.1/bin/lean}"
"$L" --version | tee version
grep -q 'version 4\.37\.1,' version
sha256sum lean/Weyl.lean
if grep -nE '\b(sorry(Ax)?|admit|axiom|unsafe|native_decide)\b' lean/Weyl.lean;then exit 1;fi
cp lean/Weyl.lean Base.lean
awk '/^theorem / {print "#print axioms ExactCopy." $2}' lean/Weyl.lean > checks
test "$(sort -u checks | wc -l)" = 50
cat checks >> Base.lean
"$L" -j 2 -DwarningAsError=true Base.lean | tee ax
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' ax)" = 50
if grep -Ei 'sorry|declaration uses|error|warning' ax;then exit 1;fi
echo '50 distinct axiom queries passed'
i=0
while IFS='|' read -r name expr;do
 i=$((i+1))
 sed "$expr" lean/Weyl.lean > Bad$i.lean
 echo "Mutant $i $name $expr"
 diff -U0 --label original --label modified lean/Weyl.lean Bad$i.lean || test "$?" = 1
 if cmp -s lean/Weyl.lean Bad$i.lean; then exit 2; fi
 if "$L" -j 2 Bad$i.lean >err 2>&1;then echo SURVIVED;exit 3;fi
 low=$(awk -v n="$name" '$1=="theorem"&&$2==n{print NR}' Bad$i.lean)
 high=$(awk -v m="$low" 'NR>m && $1=="theorem" {print NR;exit} END{if(!NR)exit 1}' Bad$i.lean)
 line=$(grep -m1 'error:' err | cut -d: -f2)
 test "$line" -ge "$low" && test "$line" -lt "${high:-999}" || { cat err;exit 4; }
 head -18 err
 echo REJECTED
done <<'END'
curvatureDefect|s/-2\*W+2\*A = -2/-2*W+2*A = -3/g
rtDisc|s/4\*(-6\*m)/4*(-5*m)/
kasnerTime|s/(1+x)\*(a+b-q)=b-c/(1+x)*(a+b-q)=b+c/
waveNull|s/n ≠ 4/n ≠ 0/
bianchiJ|s/3\*z\*(z+1)\*s\^2/2*z*(z+1)*s^2/
tripleCoeffs|s/h4 : c\*f=0/h4 : c*f=1/
nkIndicial|s/4\*(3\*q\/2)/4*(2*q\/2)/
constantRatioBezout|s/z\^2-4\*z+1/z^2-3*z+1/
waveTransport|s/u-v=6\*a+2\*c/u-v=6*a-2*c/
waveCommute|s/(c\*b-db)=0/(c*b+db)=0/
END
test "$i" = 10
