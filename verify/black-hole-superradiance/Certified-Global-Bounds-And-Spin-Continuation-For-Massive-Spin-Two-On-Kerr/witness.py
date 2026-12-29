if not __debug__:
    raise SystemExit("Unoptimized Python required")
"""Independent integer and rational evaluation, no FLINT dependency."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import re
def run(src):
    cpp=(src/'spin2_gen4_cert.cpp').read_text()
    x=list(map(int,re.search(r'long x\[N\]=\{(.*?)\};',cpp)[1].split(',')))
    sums=[0]*12
    bound=[0]*41
    seen=set()
    for line in (src/'energy.inc').read_text().splitlines():
        k,i,j,n=map(int,line.strip('{},').split(','))
        assert 0<=j<=i<41 and (k,i,j) not in seen
        seen.add((k,i,j))
        sums[k]+=n*x[i]*x[j]*(1 if i==j else 2)
        bound[i]+=abs(n)
        if i!=j:bound[j]+=abs(n)
    assert len(x)==41 and max(bound)*(2**42+1)<2**62
    print(len(seen),'entries, max absolute row sum over generators',max(bound))
    k=Q('.5851005964749818')
    z=1-k
    A=(1+k*k)**2-k*k*z*z
    # Multiply the quotient numerator through by A^(3/2).
    G=sums[0]
    D=z*A*sums[1]
    C=k*k*((1+k*k)**2-4*k**3)*sums[2]-k**3*z*(3+k*k)*sums[3]
    F=z*k**3*(A*sums[6]+(k*z)**2*sums[7]-k*z*(1+k*k)*sums[8])
    assert G>0 and D>0 and F>0
    scale=10**36
    def sq(t):
        m=isqrt((t*scale**2).__floor__())
        return Q(m,scale),Q(m+1,scale)
    a,b=sq(A)
    u,v=sq(D*F)
    lo=(C+2*u)/(2*G*A*b)
    hi=(C+2*v)/(2*G*A*a)
    assert Q('.58722635')<lo<hi<Q('.58722640')
    print("min Rayleigh enclosed (units 1e-28)",int(lo*10**28),int(hi*10**28)+1)
    print("optimizing d (units 1e-16)",int(sq(F/D)[0]*10**16),int(sq(F/D)[1]*10**16)+1)
if __name__=='__main__':run(Path(__file__).resolve().parent)
