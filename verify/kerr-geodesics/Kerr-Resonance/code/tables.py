"""Directed fixed-point endpoints of hypergeometric functions."""
if not __debug__: raise RuntimeError("run with assertions")
from flint import arb,ctx
ctx.prec=170
def out(*values):
    a=[]
    for f in values:
        t=f*(1<<41)
        n=int(t.lower().floor().unique_fmpz())
        assert n<=t.lower() and t.upper()<n+2 and abs(n)<2**52
        a.append(str(n))
    print(" ".join(a))
def h(v,depth):
    C=arb(1)
    H=[]
    for i in range(depth+1):
        H.append(C*v.hypgeom_2f1(arb(1)/4+i,arb(3)/4+i,1+i))
        C*=arb((4*i+1)*(4*i+3))/(16*(i+1))
    a=H[1]/H[0]
    if depth==1:return a
    b=H[2]/H[0]-a*a
    return a,b,H[3]/H[0]-3*a*b-a**3
for i in range(3585):
    v=arb(i)/4096
    a,b,c=h(v,3)
    out(a,b,c,(1-v)*a,a-(1-v)*b,2*b-(1-v)*c)
for i in range(3,41):
    for j in range(129):
        q=arb(128+j)*arb(2)**(-i-8)
        out(q*h(1-q,1))
