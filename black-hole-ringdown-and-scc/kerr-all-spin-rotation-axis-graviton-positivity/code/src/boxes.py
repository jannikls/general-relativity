"""Construct exact rational u panels and conservative Qhat hulls from fresh angular results."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from fractions import Fraction as F
import bisect
from tailc import tail
from flint import arb,ctx
S=[F(i,100) for i in range(20)]+[F(i,200) for i in range(40,65)]+[F(12,37)]
CELLS=list(zip(S,S[1:]))
AT=[list(map(F,l.split()[:5])) for name in ['ang0.txt','angx0.txt'] for l in open(name)]
assert len(AT)==747 and AT[0][0]==F(1,5) and AT[-1][1]==40
assert all(x[1]==y[0] for x,y in zip(AT,AT[1:]))
assert all(x[1]>x[0] and x[3]>x[2]>2 and x[4]>1 for x in AT)
A=[x[0] for x in AT]
L,H,W,K=tail(40)
assert L>arb('4.9907') and H<arb('5.0512') and W>arb('.9603') and K>arb('1.5618')
def box(a,b,x,y):
    lo=x/b
    hi=y/a if a else F(10**10)
    r=AT[bisect.bisect_right(A,lo)-1:bisect.bisect_right(A,hi)] if lo<40 else []
    if hi>=40:r=r+[[0,0,F(49907,10000),F(50512,10000),F(9603,10000)]]
    assert lo>=A[0] and r
    q0=int(min(t[2] for t in r)*10000)-1
    q1=int(max(t[3] for t in r)*10000)+2
    g=int(min(t[4] for t in r)*10**9)-1
    return (a,b,x,y,q0,q1,g)
def grid(b,fine):
    x=F(3,10) if b<F(1,5) else F(8,25)
    while x<F(11,5):
        y=x+(F(1,50) if x<F(3,5) else F(1,40) if x<F(3,2) else F(1,25))
        if fine:
            yield x,(x+y)/2
            yield (x+y)/2,y
        else: yield x,y
        x=y
def records():
    for fine in (False,True):
        for i,(a,b) in enumerate(CELLS):
            if fine and a<F(27,100):continue
            for x,y in grid(b,fine):yield i,fine,box(a,b,x,y)
if __name__=='__main__':
    with open('jobs.txt','w') as f,open('index.txt','w') as idx:
        for i,fine,(a,b,x,y,q0,q1,g) in records():
            print(*(j for z in (a,b,x,y) for j in (z.numerator,z.denominator)),q0,q1,file=f)
            print(i,int(fine),a,b,x,y,g,file=idx)
    print(ctx.prec,len(CELLS),len(AT),float(min(t[4] for t in AT)),float(max(t[3]-t[2] for t in AT)))
