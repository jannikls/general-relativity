"""Recompute displayed quantities on a remote host with Arb. No upstream imports."""
from flint import ctx,arb as A
import flint,platform,sys
from math import factorial,isqrt
from fractions import Fraction as F
from pathlib import Path
print("trace",sys.version,flint.__version__)
ctx.threads=1
def check(tag,x):
    if not x: raise ArithmeticError(tag)
def narrow(tag,value,expected):
    check(tag,value.is_finite() and value.rel_accuracy_bits()>=ctx.prec-24 and
        abs(value-expected)<abs(expected)*A(2)**(25-ctx.prec))
    print(tag,value.str(33),value.rel_accuracy_bits())
def coefficients():
    pi=A.pi()
    H=-A(factorial(5))/32
    # Propagate a real unit amplitude at V = 1 to shear in physical units.
    for mass in (A(1),A(7)/5,A(9)/4):
        scale=2*mass**2
        shear=-scale**5/(16*mass**4*4) # coefficient of v^(-4)
        norm=2*mass**2/(4*pi)*shear**2/7/H**2/scale**7
        narrow('pi-free mass check / pi',norm,1/(100800*pi))
        check('unit denominator sensitivity',norm>1/(100801*pi))
    E=A(3)*A(factorial(3))**2*7/(4*factorial(7)**2*2**7*64*144*pi)
    # integrate z^6*(1-z/3)^2 by Simpson-like moment sum
    T=sum(A(c)/(7+i) for i,c in enumerate([9,-6,1]))/(9*64*30**2*4**7*pi)
    narrow('energy',E,1/(158544691200*pi))
    narrow('trace',T,163/(2140353331200*pi))
    narrow('ratio',T/E,A(326)/27)
    narrow('family',A(45)**7*4/(15**9*7168*pi),243/(44800*pi))
    check('trace stronger',T>12*E)
    eta=1-(A(49)/50)**2
    exact=2*(1+eta.sqrt())/eta.sqrt()
    narrow('counterexample',exact,2+100/A(99).sqrt())
    check('finite equality fails',exact>12 and exact<A('12.051'))
    # Both signs with positive D and nonlinear J. Discriminant factored to avoid cancellation.
    for sign in (-1,1):
        m=A(3)/2
        d=A(5)/7
        eps=sign*A(2)**-40
        J=m*m-2*m*eps**2*d
        val=2*m**2/((2*d/m)*(m*m+J)).sqrt()+abs(eps)*2*m
        check('limit sample',abs(val-m*m.sqrt()/d.sqrt())<A('3e-12'))
    for a,b in [(0,0),(-2,3)]:
        Q=(a*A(a)+b*A(b))/(4*pi)
        check('Q', Q>0 if a or b else Q==0)
        if not (a or b):
            check('cubic',Q*A(0,20)+(a*A(0,22)+b*A(0,15))/(2*pi)==0)
    print('separation and signs PASS')
def leg(n,x):
    # Explicit Legendre polynomials, unnormalised.
    return (63*x**5-70*x**3+15*x if n==5 else 231*x**6-315*x**4+105*x**2-5)
def read(fn):
    lines=Path(fn).read_text().splitlines()
    hdr=lines[0].split()
    b,m,bits,K,workers,n,lo,hi=map(int,hdr[3:])
    check('layout',hdr[0]=='#' and n in (5,6) and m in (2,3) and len(lines)==1+(n+1)*(hi-lo))
    flux=[];ratios=[]
    for k in range(lo,hi):
        t=800*2**k
        N=(isqrt(b*b*2**k-1)//32+1)*32
        j0=1+(k-lo)*(n+1)
        moment=[A(0) for _ in range(2*n)]
        last=A(2)
        D=A(0)
        kd=A(0)
        for j,row in enumerate(lines[j0:j0+n+1]):
            N0,t0,z,w,v,*r=row.split()
            check('shape',(int(N0),int(t0),len(r))==(N,t,2*m+2))
            R=list(map(A,r))
            check('finite',all(i.is_finite() for i in R))
            check('time',abs(A(v)*A(z)/t-1)<A('6e-26'))
            for delta in [abs(R[-2]/R[0]-1),abs(R[-1]/R[m]-1)]:
                if delta.upper()>kd: kd=delta.upper()
            if j==0:
                check('cut',(F(z),F(w),F(v))==(1,0,t))
                continue
            x=4*A(z)-3
            rad=A('1e-37')
            check('root',leg(n,x-rad)*leg(n,x+rad)<0)
            Z=A(z)+A(0,'1e-37')
            W=A(w)+A(0,'1e-37')
            check('order',Z<last and Z>A(1)/2 and Z<1 and W>0)
            last=Z
            # Verify Gauss weights via all moments through degree 2n-1.
            for j in range(2*n):moment[j]+=W*Z**j
            # Integrate at printed weights/nodes with explicit primitive padding.
            I=[i*(1+A(0,'1e-24')) for i in R[m:2*m]]
            D+=W*t*sum((a/16)**2 for a in I)/(2*A.pi()*Z**2)
        for i,v in enumerate(moment):
            check('moment',v.contains((1-A(2)**(-i-1))/(i+1)) and v.rel_accuracy_bits()>=112)
        H=6*(3660+476)
        pred=H**2*2**7/(100800*A.pi())*(A(t)**(-7)-A(2*t)**(-7))
        r=D/pred
        print(fn,t,N,'ratio',r.str(23),'max K diff <=',kd.str(6))
        check('positive narrow band',r>A('.86') and r<1 and r.rel_accuracy_bits()>=75)
        flux.append(D);ratios.append(r)
    if lo==7:
        slope=(flux[1]/flux[0]).log()/A(2).log()
        print('EXT',fn,'Q',*(q.str(25) for q in flux),'slope',slope.str(25),'sum/infinite',((127*ratios[0]+127*ratios[1]/128)/128).str(21))
        check('published rounding',abs(ratios[1]-A('0.999090'))<A('5e-7') and abs(slope+A('6.998824'))<A('5e-7'))
        return ratios[1],slope
for bits in (256,512):
    ctx.prec=bits
    print('BEGIN',bits)
    coefficients()
    final=[i for i in map(read,sys.argv[1:]) if i is not None]
    check('two extensions',len(final)==2)
    diff=abs(final[1][0]-final[0][0])
    print('absolute ratio spread',diff.str(16))
    check('spread',diff<A('1.3e-10') and diff>A('1.0e-10'))
    print('INDEPENDENT ARB PASS',bits)
