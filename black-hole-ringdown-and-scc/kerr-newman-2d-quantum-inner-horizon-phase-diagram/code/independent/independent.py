"""Generate coefficients by differentiating shifted moments. No target imports or data."""
from fractions import Fraction as R
from math import comb, factorial as fac, lcm
import flint as fl
from flint import arb, fmpq
def require(test):
    if not test: raise ArithmeticError("independent test failed")

def bernoulli(n): # solve exponential generating function triangular equations
    b=[R(1)]
    for i in range(1,n+1):
        b.append(-sum(comb(i+1,j)*a for j,a in enumerate(b))/(i+1))
    return b[n]

def row(t,weyl=False,interference=1):
    # J(h)=-int_0^inf s^n (s-h)^k N(s-h) ds. h=m*alpha.
    # Combine J(h)+(-1)^(n+k+1) J(-h). The (n+1)th derivative
    # is n! * (-h)^k for bosons, minus this for fermions.
    v=[R(0)]*11
    def add(m,n,k,c,j=0):
        c=R(c) if weyl else R(c,9)
        for i in range(n+1):
            p=n+k-i
            if p%2:
                coeff=abs(bernoulli(p+1))/(2*p+2)
                if weyl: coeff*=1-R(1,2**p)
                v[i+j]-=c*coeff*(2 if m else 1)*comb(n,i)*m**i
        if m:
            w=n+k+1
            v[j+w]+=c*(-1)**(k+int(weyl))*m**w*R(fac(n)*fac(k),fac(w))
    if weyl:
        add(R(1,2),2,1,R(1,4))
        add(R(1,2),2,3,1)
    else:
        for m in range(3):
            D=[1-t,1+t/2,0][m]
            H=[1-t,1-t/2,1+t][m]
            for k in (2,4):
                add(m,5,k,H)
                if m<2:
                    add(m,3,k,4*D)
                    add(m,3,k+2,D)
                    add(m,3,k,(4-m*m)*H,2)
                    add(m,3,k+1,-3*m*t*interference,1)
    require(not any(v[1::2]))
    return v[:7:2] if weyl else v[::2]

def integers(v):
    scale=lcm(*(c.denominator for c in v))
    return [int(c*scale) for c in v]

def certified(name,v):
    # FLINT isolates complex roots of the original integer polynomial in y.
    poly=fl.fmpz_poly(integers(v))
    cand=[z.real for z,m in poly.complex_roots() if z.imag.contains(0) and z.real>0 and m==1]
    require(len(cand)==1)
    y=cand[0]
    lam=(1+1/y).rsqrt()
    digits=66 if fl.ctx.prec==256 else 100
    print(name,'alpha',y.sqrt().str(digits+3),'lambda',lam.str(digits+3))
    for n in (55,digits):
        b=10**n
        a=int((lam*b).floor().unique_fmpz())
        def sign(u):
            # exact homogeneous integer evaluation in the slope
            return sum(c*u**(2*i)*(b*b-u*u)**(len(v)-1-i) for i,c in enumerate(integers(v)))
        require(sign(a)<0<sign(a+1))
        require(arb(fmpq(a,b))<lam<arb(fmpq(a+1,b)))
        print('strict',name,n,a,a+1)
    return lam

p,b,e,w=[row(R(1)),row(R(0)),row(R(-1,2)),row(0,True)]
require(sum(e)==R(-23,62370) and all(3*x==y+2*z for x,y,z in zip(b,p,e)))
print('equator at 1',sum(e),'boundary squared',-sum(e)/(sum(p)-sum(e)))
print('F2',*[x-y for x,y in zip(p,b)])
cases=dict(pole=p,avg=b,equator=e,neutrino=w)
with open('coeffs','w') as f:
    for label,v in cases.items():
        print(label,*v)
        print(label,len(v),*integers(v),file=f)
fl.ctx.threads=1
for fl.ctx.prec in (256,512):
    print(fl.ctx.prec,'bits')
    x,y,z,h=[certified(k,v) for k,v in cases.items()]
    require(x<y<arb(2).rsqrt()<z<h)
    require(x<certified('flip',row(R(1),interference=-1))<y)
