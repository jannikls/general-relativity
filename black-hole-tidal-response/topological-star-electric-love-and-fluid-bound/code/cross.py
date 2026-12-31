"""Two independent r² expansions, exterior integral, matching and energy tests."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A,ctx
from pathlib import Path
import re
ctx.threads=1
ctx.prec=384
print('bits',ctx.prec)
N=240
R=A(2)
def slope(p,scalar):
    # t=r^2, regular part c(t), common diagonal 2n(2n+5)
    C=A(1)/10 if scalar else A(3)/20
    a=(1-2*C).sqrt()
    y=[A(1)]
    if scalar:
        # shift one and two on monomials with exponent e=2+2n
        def k(e):return -2*C*e*e+(-3*C+3*p*C*C)*e
        def j(e):return -3*p*C*C*e
        # n>N, e<=2n for all contributing lower powers
        B=2*C*R+(R*(3*C+3*abs(p)*C*C)+R**2*3*abs(p)*C*C)/(2*N)
        for n in range(1,N+1):
            y.append(-(k(2*n)*y[-1]+(j(2*n-2)*y[-2] if n>1 else 0))/(2*n*(2*n+5)))
        Y=6*(1-C)/(3-6*C+2*C*C)
    else:
        # 3a-sqrt(1-2Ct)=sum b_n t^n. Multiply out, no division by a power series.
        b=[3*a-1,C]
        for n in range(2,N+1):b.append(b[-1]*C*(2*n-3)/n)
        bsum=1-(1-2*C*R).sqrt()
        B=(bsum+R*(b[0]+bsum)*C*(2+5/A(N)+2/A(N)**2)
           +6*a*C*R*(3+2*abs(p)+2*N)/(4*N*N))/b[0]
        d=[A(0)]
        for n in range(1,N+1):
            z=-sum(b[k]*d[n-k] for k in range(1,n+1))+6*C*a*(2*n+1+2*p)*y[-1]
            m=n-1
            q=z/b[0]
            d.append(q)
            y.append((q+C*(8*m*m+20*m+8)*y[-1])/(2*n*(2*n+5)))
        Y=(3-4*C)/(1-2*C)
    assert B<1
    C0=sum(R**n*abs(v) for n,v in enumerate(y))
    # sum 2^-j from N+1 =2^-N. sum j 2^-j=(N+2)2^-N
    rem=A(0,1)*C0/R**N
    val=sum(y)+rem
    assert val>0
    return (2 if scalar else 3)+2*(sum(i*v for i,v in enumerate(y))+(N+2)*rem)/val-Y
for scalar,l,h in [(True,'1.4108988662557446455','1.4108988662557446460'),
                   (False,'-0.36937022514645821548','-0.36937022514645821502')]:
    left,right=map(A,(l,h))
    f,g=slope(left,scalar),slope(right,scalar)
    assert f*g<0
    print('scalar' if scalar else 'vortex',l,h,'surface signs',f.str(15),g.str(15))
    a,b=map(A,re.findall(r'\[.*?\]',next(l for l in Path('logs/A-roots-512.log').read_text().splitlines() if l.startswith('scalar' if scalar else 'vortex')))[:2])
    f,g=slope(a,scalar),slope(b,scalar)
    print('narrow logged endpoints including rounding uncertainty',f.str(12),g.str(12))
    assert f*g<0
    if scalar:
        u=right/10
        assert u<A('.142') and u+(1+u)*(1+3*u)/16<A('.245')
        print('scalar DEC triangle bound',(u+(1+u)*(1+3*u)/16).str(12),'surface p_t/rho',(A(1)/16-left/10).str(12))
    else:
        a=A('.7').sqrt()
        pc=(1-a)/(3*a-1)
        assert pc<A('.11')
        print('uniform p_c/rho',pc.str(12))
C=A(177)/500
h=1-2*C
# I(1) from termwise integral of t^4/(1-2Ct)^3, positive series
terms=[A((n+1)*(n+2))*(2*C)**n/(2*(n+5)) for n in range(440)]
r=(2*C)*443/441
assert r<1
I=sum(terms)+A(0,1)*terms[-1]*r/(1-r)
d=A(8)/2349*(9*C/4)**29
old=d*h**3/(10*(1-d*h**3*I))
new=A(81)/37120*C**5
assert (new/old)>1049 and (new/old)<1050
print('old new factor',*[v.str(28) for v in (old,new,new/old)])
print('PASS')
