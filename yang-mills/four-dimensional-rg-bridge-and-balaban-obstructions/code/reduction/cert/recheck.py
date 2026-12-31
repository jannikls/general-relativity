"""Independent directed-decimal Laurent convolution, for all numerical orbits."""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from math import factorial
from fractions import Fraction as F

N=118

def bessel(b,n):
    # Positive normalized series before multiplication by the leading power.
    x=b/2
    t=y=x**n/D(factorial(n))
    for j in range(1,151):
        t=t*x*x/(j*(n+j))
        y+=t
    return y,t

def laurent(s,a):
    x=a.copy()
    if s:
        for i in range(len(x)-3,-1,-1):
            x[i]+=x[i+2]
    return x

def conv(a):
    # Signed frequency pairs via the full symmetric Laurent array.
    n=len(a)
    out=[D(0)]*(2*n-1)
    for i,x in enumerate(a):
        if not x:
            continue
        out[2*i]+=x*x
        if i:
            out[0]+=2*x*x
        for j in range(i):
            z=2*x*a[j]
            out[i+j]+=z
            if j:
                out[i-j]+=z
    return out

def orbit(s,b,rows):
    with localcontext() as c:
        c.prec=112
        c.Emin=-999999999
        c.Emax=999999999
        d=lambda j:j+1 if s else 1
        w=lambda j:d(j) if s else (1 if j==0 else 2)
        def mass(a,start=0):
            return sum(w(i)*y for i,y in enumerate(a) if i>=start)
        c.rounding=ROUND_FLOOR
        low=[bessel(b,i+s)[0] for i in range(N+1)]
        c.rounding=ROUND_CEILING
        # The next ratio and all following ratios are below 1/2.
        high=[sum(bessel(b,i+s)) for i in range(N+2)]
        H=[d(i)*x/low[0] for i,x in enumerate(high[:-1])]
        tail=2*w(N+1)*d(N+1)*high[-1]/low[0]
        c.rounding=ROUND_FLOOR
        L=[d(i)*x/high[0] for i,x in enumerate(low)]
        for k in range(11):
            for j,y in enumerate(rows[k][:3],1):
                # Compare with deliberately wider outer decimals.
                c.rounding=ROUND_CEILING
                assert L[j]>=y*d(j)*(1-D('2e-42')),(s,b,k,j,L[j],y)
                c.rounding=ROUND_FLOOR
                assert H[j]<=y*d(j)*(1+D('2e-42')),(s,b,k,j,H[j],y)
            if k==10:
                break
            c.rounding=ROUND_FLOOR
            u=conv(conv(laurent(s,L)))+[D(0)]*2
            c.rounding=ROUND_CEILING
            v=conv(conv(laurent(s,H)))+[D(0)]*2
            M=mass(H)
            # Majorize every missing contribution to f^4 by its norm.
            err=tail*(4*M**3+6*M*M*tail+4*M*tail*tail+tail**3)
            hi=[v[j]-s*u[j+2] for j in range(len(v)-2)]
            top=hi[0]+err
            c.rounding=ROUND_FLOOR
            lo=[max(D(0),u[j]-s*v[j+2]) for j in range(N+1)]
            bot=lo[0]
            assert bot>0
            L=[D(1)]+[d(j)*(lo[j]/(d(j)*top))**4 for j in range(1,N+1)]
            c.rounding=ROUND_CEILING
            H=[D(1)]+[d(j)*((hi[j]+err)/(d(j)*bot))**4 for j in range(1,N+1)]
            tail=((mass(hi,N+1)+err)/bot)**4

def exact_small(g):
    # On side 2, the three determinants are rational. On side 4
    # pair every conjugate 2+sqrt(2) with 2-sqrt(2).
    def product(L,j):
        p={(0,0):1}
        for axis in range(4):
            if axis<j:
                slots=[(2,0)]*2 if L==2 else [(2,1),(2,-1)]*2
            else:
                slots=[(0,0),(4,0)] if L==2 else [(0,0),(2,0),(4,0),(2,0)]
            h={}
            for (x,y),m in p.items():
                for a,b in slots:
                    key=(x+a,y+b)
                    h[key]=h.get(key,0)+m
            p=h
        v=1
        for (x,y),m in p.items():
            if y>0:
                assert p[x,-y]==m
                v*=(x*x-2*y*y)**m
            elif y==0 and x:
                v*=x**m
        return v
    def factor(L):
        a,b,c=(product(L,j) for j in range(3))
        return F(32*a**3,L**6*b*b*c)
    # Machin's identity, with alternating series brackets.
    def atan(n):
        lower=sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(48))
        return lower,lower+F(1,97*n**97)
    a,b=atan(5)
    c,d=atan(239)
    for L in (2,4):
        lo,hi=g[L]
        r=2*factor(L)**2
        assert F(lo)**2<r*(16*a-4*d)<r*(16*b-4*c)<F(hi)**2

def check(g,data):
    exact_small(g)
    for s,tag in enumerate(['A','S']):
        for t in [*range(5,201,5),23]:
            orbit(s,D(t)/10,[data[tag,t,k] for k in range(11)])
    print('Exact small determinants and 82 independent Laurent orbits passed')

