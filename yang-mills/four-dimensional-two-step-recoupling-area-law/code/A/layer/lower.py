"""Compute open-block trial lower bounds and initial SU(2) cover using the pinned layer formulas."""
import os,sys
sys.path.insert(0,'bin/v3')
import boxes3 as B
C=B.cert2
from flint import arb as R, ctx
assert ctx.prec==int(os.environ['BITS'])
# Avoid binary64 tie breaking in endpoint extrema. Check the resolvent
# denominators before division even when the pinned source omits an assert.
C.mx=lambda *v:max(map(C.hi,v))
C.mn=lambda *v:min(map(C.hi,v))
import inspect
def prepare(m,f,*pairs):
    code=inspect.getsource(f)
    for old,new in pairs:
        assert code.count(old)==1
        code=code.replace(old,new)
    exec(code,vars(m))
prepare(B,B.layer,("l = hi(","assert jj < 1; l = hi("),("cc*j/(1-jj)","q1*jj/(1-jj)"))
prepare(B,B.torus,("l = hi(","assert jj < a; l = hi("),("cc*j/(a**2*(a-jj))","qj*jj/(a**2*(a-jj))"))
def bound(b):
    assert b<=R("1.05")
    return R("1.035")
for i in [*range(1016000,1024800,50),*range(1024800,1024950,5),*range(1024950,1025100),*range(1025100,1028001,50)]:
    b=R(i)/1000000
    z=B.low(b,4,bound)
    print(i,int((z*10**12).lower().floor().unique_fmpz()))
    C._c.clear()
