"""Evaluate the continuous formulas at any rational fraction of the arc and polar cosine."""
import argparse
from fractions import Fraction
from flint import arb, ctx
__author__ = "Jannik Schilling"

def value(f):
    return arb(f.numerator)/f.denominator

def compensator(z,x,limit):
    # Positive diagonal Schur pivots for degrees >=2. Use the independent
    # column-sum identity and the uniform residual for the final error.
    d,up,down={},{},{}
    for n in range(limit,0,-2):
        up[n]=z*n*(n-1)*(n+1)*(n+2)/(2*n+1)/(2*n+3)
        down[n]=z*(n*(n-1)*n+2*n*(2*n+1))*(n-1)/(2*n+1)/(2*n-1)
        d[n]=(1+z)*n*(n+1)+2*(1-z)-up[n]-down[n]
        if n<limit:d[n]-=down[n+2]*up[n]/d[n+2]
        if not d[n]>0:raise ValueError("unresolved pivot")
    c=-arb(2)/3/d[2]
    w=arb(2)/3-down[2]*c
    p0,p1=arb(1),x
    for n in range(2,limit+1):
        p0,p1=p1,((2*n-1)*x*p1-(n-1)*p0)/n
        if n%2==0:
            if n>2:c=-c*up[n-2]/d[n]
            w+=2*(1-z)*p1*c
    residual=abs(c*up[limit]).upper()
    if not residual<arb('1e-60'):raise ValueError('tail')
    return w+arb(0,residual)

def evaluate(angle,x):
    if not 0<=angle<=1 or not -1<=x<=1:raise ValueError('domain')
    bits=angle.denominator.bit_length()
    ctx.prec=512+10*bits
    x=value(x)
    pi=arb.pi()
    chi=value(angle)*pi/2
    a=chi.sin() if angle!=1 else arb(1)
    q=chi.cos() if angle!=1 else arb(0)
    z=a*a
    r=1+z
    G=1+z*x*x
    v=compensator(z,x,192+2*bits)
    integral=(5+3*z)/(4*r*r)+3*(a.atan()/a if angle else arb(1))/4
    local=(398*16-6576*r*q**4*integral)/2880
    scaled=a*(1-x*x)*q*q/G + a*r*v*(1-z*x*x)/G**2
    out=dict(a=a,q=q,local=local,area=local-(2 if angle else 3),Tq=1/r,
             Teq=3/(4*pi**2*r),c_tensor=arb(3)/2,B_over_m=2*q/r,
             w=v,lift=12*pi/(3+z),q_b=scaled,HJJ=(1-3*z)/r**3,
             HJQ=-a*q*(3-z)/r**3,HQQ=2*z*(3-z)/r**3)
    if angle!=1:out.update(alpha=a*r*v/q**2,b=scaled/q)
    for name,y in out.items():
        if not (y.is_finite() and y.rad()<arb('1e-45')):
            raise ArithmeticError('unable to certify 40 absolute places for '+name)
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fraction',type=Fraction,help='2 chi / pi in [0,1]')
    parser.add_argument('x',type=Fraction,nargs='?',default=Fraction(0),help='polar cosine')
    args=parser.parse_args()
    for name,v in evaluate(args.fraction,args.x).items():print(name,v.str(48+max(0,len(str(args.fraction.denominator))*2)))
