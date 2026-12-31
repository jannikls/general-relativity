#!/bin/sh
# Nonzero exit is insufficient. Verify the failing expression.
set -eu
py=${PYTHON:-python3}
export TMPDIR="$PWD"
reject(){
  if "$py" -B "$1" 256 > trial.log 2>&1; then echo "SURVIVED $1";exit 1;fi
  grep 'AssertionError' trial.log >/dev/null
  grep -F "$2" trial.log >/dev/null
  echo "REJECTED $1"
  grep 'TOTAL upper' trial.log || true
  tail -4 trial.log
}
sed 's/k\*eta\*pi\/(3\*c)/k*eta*pi\/(6*c)/' scalars.py > angular.py
reject angular.py 'assert (exact-correct)'
sed 's/diff=ans-pi\*S.sqrt()\/2/diff=ans-pi*S.sqrt()\/4/' scalars.py > normalization.py
reject normalization.py 'assert diff.contains'
sed 's/ell=R(14)/ell=R(20)/' scalars.py > too_many_low.py
reject too_many_low.py 'assert low<'
sed 's/0.036131/0.031131/' params.json > smaller.json
sed 's/params.json/smaller.json/' certify.py > weak.py
reject weak.py 'assert r-l>'
sed 's/0.395"/0.71050697"/' params.json > high.json
sed 's/params.json/high.json/' certify.py > heavy.py
reject heavy.py 'assert total<'
sed 's/3.479151/3.479150/' certify.py > tight.py
reject tight.py 'assert total<'
echo '6 checks rejected'

# Also test the actual mark function used by build(). Undercharges can pass
# an upper-sum assertion. Keep the archived certificate and its hashes intact.
"$py" -B - 256 <<'PY'
from pathlib import Path
assert __debug__
source=Path('certify.py').read_text()
anchor='    A,D=loc(width[j]);A2,D2=loc(w2)'
assert source.count(anchor)==1
probe="""
    for tau in (width[j],w2):
        intercept0, position0 = loc(tau)
        variance = (a*tau)**2
        # Trace and determinant for two real normal coordinates.
        prob = pf[j]
        ratio = rr[j]
        avg = sg**2*((1-prob)+prob*(3/(4*ratio))/(1-1/(4*ratio)))
        level = prob*(3*R(1)/4)/(1-R(1)/4)**2
        want = log(variance/sg**2) + level*log(ratio) - 1 + avg/variance
        assert abs(2*b*tau**2*position0-1)<R('1e-40'), 'position charge'
        assert abs(b*intercept0-want)<R('1e-40'), 'level charge'
"""
def verify(text):
    exec(compile(text.replace(anchor,anchor+probe),'checked_marks.py','exec'),{})
verify(source)
print('Passed all mark checks')
for old,new,msg in [('1/(2*b*w**2)','1/(4*b*w**2)','position charge'),
                    ('4*pf[j]*log(rr[j])/3','pf[j]*log(rr[j])','level charge')]:
    assert source.count(old)==1
    try:
        verify(source.replace(old,new))
    except AssertionError as err:
        if str(err)!=msg:raise
        print('REJECTED',msg)
    else:
        raise RuntimeError('mutant survived: '+msg)
PY
