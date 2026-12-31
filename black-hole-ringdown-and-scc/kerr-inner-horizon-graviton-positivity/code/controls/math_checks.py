"""Remote-only algebra and separate exterior calculation."""
import sympy as s
from fractions import Fraction as R
from flint import arb as A,ctx
import re
from pathlib import Path
assert __debug__
def ident(tag,expr):
    assert s.cancel(expr)==0,tag
    print('IDENTITY',tag)
z,m,t,w,d,Q,E,r,x,u,C,i,j=s.symbols('z m t w d Q E r x u C i j',real=True)
a=2*z/(1+z*z);delta=1-a/z;kh=(z*z-1)/4
freq=m*z/2+kh*t
ident('Kerr',delta**2+a**2-1)
ident('inner shift',a/(2*(1-delta))-z/2)
ident('inner surface gravity',delta/(2*(1-delta))-kh)
ident('outer X/pi',(2*(1+delta)*freq-a*m)/delta-z*(2*m+z*t))
ident('sigma',(2*freq-a*m)/delta-2*freq-t)
ident('integral J',1/(8*(1-delta))-(1+z*z)/16)
ident('normalized potential',7-(E-(w*w*(1-d*d))+2*w*(2*(1-d)*w-d*t))/(w*w)-(4+4*d-d*d+2*d*t/w-E/(w*w)))
# Direct substitution H = exp(-i integral K/Delta) R, Y=Delta^2 R
Delta=(r-1)**2-d*d
mu=s.Symbol('ma')
K=(r*r+1-d*d)*w-mu
ld=(2*s.diff(Delta,r)+s.I*K)/Delta
ident('H derivative',2*Delta*ld-s.diff(Delta,r)-6*(r-1)-2*s.I*K)
ident('H coefficient',Delta*(s.diff(ld,r)+ld**2)-s.diff(Delta,r)*ld+
    (K**2-2*s.I*s.diff(Delta,r)*K)/Delta+8*s.I*w*r-Q+2-(10*s.I*w*r-Q+6))
# Sign table, covariance and the scaled current
b,n,X,Y,absG=s.symbols('b n X Y g') # X,Y here denote exponentials of absolute exponents.
for sp,sq in [(1,1),(-1,1),(-1,-1)]:
    xx=X**sq; yy=Y**sp
    B=n+int(sp!=sq);A0=B+sp*sq
    N=sp*sq*B
    T=(xx/yy+yy/xx)-N*(xx-1/xx)*(yy-1/yy)
    S=yy/xx+1/(xx*yy)-T
    nx=1/(X**2-1);ny=1/(Y**2-1)
    result=n-ny if sq>0 else 1+n+ny
    R0=1-sq*absG
    warm=R0*(ny+int(sp>0))
    interference=warm-B*(nx+int(sq<0))-R0*A0*(nx+int(sq>0))
    raw=((1+2*nx)*(B+R0*A0)+absG*A0+2*interference-1-2*ny)/2
    ident(f'covariance {sp} {sq}',raw-absG*result)
    ident(f'trace numerator {sp} {sq}',S/(X-1/X)/(Y-1/Y)-result)
    if sq>0:
        ident(f'rescaled D {sp}',(-yy/xx*T+(yy/xx)**2+1/(xx*xx))/(1-1/(xx*xx))/(yy*yy-1)-sp*result)
    ident(f'rescaled node {sp} {sq}',-yy/xx*T-((1-1/xx**2)*(yy**2-1)*N-1-(yy/xx)**2))
# Pointwise identities underlying same-offset, kinetic and restricted moment bounds
def V(j):return (j*x+2)**2/(1-x*x)+4*j*C*x-j*j*C*C*x*x
ident('transfer difference',(V(j)-V(i))*(1-x*x)/(j-i)-(j+i)*x*x*(1-C*C+C*C*x*x)-4*x*(1+C-C*x*x))
b0,b1=s.symbols('A B')
ident('transfer remainder',2*b0*(b0*x*x-b1*x)+b1**2*(1-x*x)-(b0*x-b1)**2-(b0*b0-b1*b1)*x*x)
ident('kinetic square',(1-C)*((x+2*u)**2+4*C*u*x-C*C*x*x)+4*u*u*(1+C)-(1+C)*((1-C)*x+2*u)**2-4*u*u*(1-C))
ident('outer moment',V(1/u)*u*u*(1-x*x)-x*x*(1-C*C+C*C*x*x)-4*x*u*(1+C-C*x*x)-4*u*u)
ident('Jacobi excess',V(m)*(1-x*x)-((4-b1*b1)*(1-x*x)+(b0*x+b1)**2+x*x*(m*C*x-2)**2)
      .expand().subs(b0*b1,2*m*(1+C)).subs(b0**2,m**2*(1-C**2)-b1**2))
# Absolute binary64 allowances + mesh geometry
def gam(j):return R(j,2**53-j)
for B0,err,a0,pad in [(2048,'1e-12',256,'2e-7'),(100000,'1e-10',1000,'7e-6'),(400000000,'6e-8',48000,'.03')]:
    e=R(err)
    need=e+8*(512*e+(B0+e)*R('1e-12'))+gam(32)*(a0*a0+B0+8*512*B0)
    print('padding',B0,float(need),pad,'ratio',float(R(pad)/need))
    assert need<R(pad)*(1-gam(2))
assert gam(66000)<R('1e-11')
print('gamma66000',float(gam(66000)))
assert R('1.68')/6-R('.4')*R('.36')-R('.005')-R('.06')>R('.07')
assert R('1.68')/R('5.4')+R('.4')*R('.36')+R('.60')+R('.005')+R('.13')<R('1.2')
assert R('1.69')/6-R('.36')*R('.38')-R('.01')>R('.07')
assert R('1.69')/R('5.4')+R('.36')*R('.38')+R('.42')+R('.01')<R('1.2')
assert 1/(2*(A('.07').cosh()-1))<205 and A('1.2').cosh()**2<4
# Independent implementation of the six costs. Use log slopes, integral
# ceilings, closed power sums and pi in a separate Python Arb environment.
def exterior(x,y):
    p=A.pi(); q=A(y)/10**6; start=A(x)/10**6
    U=q/2; J=(1+q*q)/(16*p**2); K=(q*q-1)/4; k=(start*start-1)/4
    d=(q*q-1)/(q*q+1); L=840; M=3401; alpha=A(8)/25
    assert U<A('3.01') and k>3 and K<9
    assert 1-8/A(L)**2-4*alpha/L-8*alpha**2>A(4)/25
    ratios=[]
    def series(v,base,power,N):
        ratio=base*((N+1)/A(N))**power
        assert ratio>0 and ratio<1
        ratios.append(float(ratio))
        return v/(1-ratio)
    B=(d*alpha/2+A(2)/5*(1+(5*d*alpha/8).log())).exp()
    v=3*L*J/k**2*200*(L*(1+alpha))**4*alpha*L*2*K/p*(1+8*p*L/k)*A(10).sqrt()
    one=series(v*B**L,B,7,L)
    t=(alpha-U/14)/K
    assert t*L>2 and 2*p/K>5/A(L)
    B=(-2*p*t).exp()
    two=series(1200*L**6*J/k**2*(4+alpha)**5/(2*p/K-5/A(L))*B**L,B,6,L)
    assert 2*p-1/A(14)-36/A(5*L+126)>5
    three=160*J*L**2*(5*L+126)**4*14/((28*p).exp())
    four=A(0)
    for line in Path('data/wings.inc').read_text().splitlines():
        m,l=map(int,line.split())
        T=A(11)/4 if m==l>=165 else A(29)/10
        c=m+U*T; v=c*(4+c); n=2*l+1; e=l*(l+1)
        w=(c+2)**2/2; b=w.max(A(n)/2)
        g=(1+(w/b)**2)*(b*p/2+(e+w+b+A(1)/4).sqrt())
        g=g.min(2*(1+(v/n)**2)*(n*p/2+(e+4*c+n+A(1)/4).sqrt()+A(1)/2))
        if m>2:g=g.min((e+v)/(m-2))
        four+=J*(2 if m<=9 else 4)*g*T/(2*p-6/T)/(2*p*T).exp()
    def weight(a):
        T=A(a)/100
        return J*15600*T/((2*p-3/T)*(2*p*T).exp())
    def ss(m):return m*(m+1)*(2*m+1)//6
    five=A(0);prev=7
    for m,T in [(8,255),(10,290),(12,350),(15,420),(37,480),(1169,530),(3400,620)]:
        five+=weight(T)*(ss(m)-ss(prev));prev=m
    six=series(weight(620)*M**2,(-62*p/(5*M)).exp(),5,M)
    return [one,two,three,four,five,six],ratios
for b in (256,512):
    ctx.prec=b
    hits=0
    for line in Path('logs/wings.log').read_text().splitlines():
        if not line.startswith(f'ROW {b} '):continue
        info,t=line.split(' : ')
        lo,hi=map(int,info.split()[-2:])
        costs,ratios=exterior(lo,hi)
        vals=[A(v) for v in re.findall(r'\[[^\]]+\]|\S+',t)]
        assert len(vals)==7 and all(x.overlaps(y) for x,y in zip([sum(costs)]+costs,vals))
        assert (sum(costs)*10**6).ceil().unique_fmpz()==(vals[0]*10**6).ceil().unique_fmpz()
        print('EXTERIOR',b,lo,*[v.str(11) for v in costs],'micro',(sum(costs)*10**6).ceil(),'ratios',ratios)
        hits+=1
    assert hits==10
print('PASS symbolic, padding, 120 individual exterior costs and 20 totals')
