"""Compact strip and cusp certificates. Run after setup on the same FLINT context."""
import kernels as a
from kernels import R
def envelope(Y):
    p=a.pi
    c=2*p*Y
    x=(-c).exp()
    return 2*R(4).zeta()*Y**2/p**2+R(3).zeta()*(1+2*x*(1+c-x)/(1-x)**2)/(p*Y)

def cost(t,Y,m,n):
    # upper bound on the positive deficit for q!=0, from bosons minus light fermion
    # truncate retained light zero harmonics only. Dropped tail is positive.
    p=a.pi
    c=2*p*Y
    x=(-c).exp()
    # all nonzero harmonics of the deficit <= (4-n)*h + n*m^2*t*q^2*Y^2/2 exp(-c q k)
    e=x/(1-x)
    h=e*(1+c/(1-x))
    val=(4*R(3).zeta()+2*(4-n)*R(3).zeta()*h)/(p*Y**3)
    slope=n*m*m*e/(p*Y*(1-x))
    val+=slope*t
    deriv=slope
    if m>0:
        u=m*Y*t.sqrt()
        for q in range(1,101):
            z=q*u
            E=(-z).exp()
            val-=n*(1+z)*E/(p*Y**3*q**3)
            deriv+=n*m*m*E/(2*p*Y*q)
    else:
        val-=n*R(3).zeta()/(p*Y**3)
    return val,deriv

def cusp(t,Y,m,n,offsets,L):
    v,g,*_=a.evaluate("S",offsets,n,t,m,L)
    w,r=cost(t,Y,m,n)
    return v-w,g-r
def check(tag,o,n,P,B,L0=None):
    if L0 is None: L0=a.lam
    m,L=(P,L0) if n==4 else (R(0),P)
    offsets=a.spec(tag,o)
    p=a.pi
    Y=R(({("NO",4):"2.1",("IO",4):"1.25",("NO",2):"2.06",("IO",2):"2.2"})[o,n])
    d=envelope(a.rt).union(envelope(Y)).upper()-a.kernel(R(0),"H")[0]
    q=[(m*m+s)/(4*p) for s in offsets]
    T=B*R("1.4") if n==2 and o=="NO" else B
    w=sum(n*(-x*T).exp() for x in q)-4
    k=sum(n*x*(-x*T).exp() for x in q)
    margin=w+k*(T-B)-k*k*d/(8*L)
    t=B*R(".64")
    for j in range(10):
        v,g=cusp(t,Y,m,n,offsets,L)
        step=t/R(100000)
        H=(cusp(t+step,Y,m,n,offsets,L)[1]-g)/step
        t=(t-g/H).mid()
    v,g=cusp(t,Y,m,n,offsets,L)
    bound=v-g*g/(8*L)
    print("DOMAIN",tag,o,n,"Y",Y.str(5),"d",d.str(7),"margin",margin.str(7),"t",t.str(19),"cusp",bound.str(8),flush=True)
    assert margin>0 and bound>0 and t>0 and w+k*(T-B)>0 and d>0 and Y>a.rt
    return margin,bound
if __name__=="__main__":
    import sys
    a.setup(int(sys.argv[1]))
    for tag in ("60","61"):
        for o in ("NO","IO"):
            for n in (4,2):
                check(tag,o,n,*a.solve(tag,o,"H",n))

