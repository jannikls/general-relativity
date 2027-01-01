"""Reconstruct the archived sample as rationals from its generation denominators."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as R
import json,glob
from threshold import K
from math import isclose
rows=sum([json.load(open(f)) for f in sorted(glob.glob('data/scan_*.json'))],[])
results=[]
for D0,m0,k0,kd,dd,a,b in rows:
    x,y=[R(q).limit_denominator(1000) for q in (a,b)]
    C=3*x*x*y*y-x*x-y*y+8*x*y+3
    d=4*(x-y)**2/C; p=(3*x*x-1)*(3*y*y-1)/((1+x*y)*C)
    k=K(d,p)
    m=p*(3*p+2*d-1)*(4+d)/(9*d)
    delta=p*(4+d)*(p+2*d+5)/(6*d)+2*(2*d**3+15*d*d+24*d+2)/(27*d)
    assert d>0 and p>0
    for v,z in ((d,D0),(k,k0),(m,m0*(1-m0)),(delta,dd),(2*m*d**4*delta,kd)):
        assert isclose(float(v),z,abs_tol=1e-14,rel_tol=1e-10),(v,z)
    results.append((m,k))
stats=(len(rows),sum(m>=0 for m,k in results),sum(m<0 for m,k in results),sum(m<0 and k<0 for m,k in results),sum(m>=0 and k<0 for m,k in results))
print('samples, ordinary, negative mass, negative K among negative masses, negative K among ordinary',stats)
assert stats==(82,42,40,35,0)
