"""Finite enclosures complementary to the real proofs. Single threaded."""
import flint
from flint import arb as A, fmpq as Q, ctx
ctx.threads=1
print("python-flint",flint.__version__, "threads",ctx.threads)
def check(test):
    global count
    if not (test): raise ValueError('src/balls.py verification failed at original line 8')
    count+=1
def tight(a,b):
    check(a.is_finite() and a.overlaps(b))
    check(a.rel_accuracy_bits()>=ctx.prec-100)
def D(x):
    return -(1-x)*(1+2*x)**2/(4*x**3)-1
def therm(X,c,Y,d,v):
    # Mukherjee et al., Eqs. 3-7 with each horizon fraction one
    h=X**3*c*(1+3*c*c)+Y**3*d*(1+3*d*d)
    g=4*A.pi()*h+X**4*(1+3*c*c)*(1+(1-c*c).sqrt())+Y**4*(1+3*d*d)*(1+(1-d*d).sqrt())
    b=(c*X*(73*X+45*Y)+d*Y*(73*Y+45*X))/3
    n=X*Y
    l=v.log()
    a=3/(128*n)
    H=a/v**5*(-10*v**5*h*(3*l+1)/9-5*v**7*h*(952*n+995)/168+5*v**8*(3*l-1)*(-4*g+h*b)/9)
    red=a*(-10*h*l/3-5*v*v*h*(952*n+995)/168+5*v**3*l*(-4*g+h*b)/3)
    clocks=a*(-10*h/9-5*v**3*(-4*g+h*b)/9)
    tight(H,red+clocks)
    check(g-4*A.pi()*h>0)
    if c==0 and d==0:
        tight(H,a*(X**4+Y**4)*40/9*v**3*(1-3*l))
        check(H>0)
    return H
def cutoff(t):
    # Binary search in Q. Verify an outward pair of endpoints with Arb.
    a,b=Q(0),Q(1)
    for _ in range(ctx.prec-20):
        m=(a+b)/2
        if 4*t*m**3<1+3*m:a=m
        else:b=m
    a-=Q(1,2**(ctx.prec-20))
    b+=Q(1,2**(ctx.prec-20))
    check(D(A(a)) < -A(t) and D(A(b)) > -A(t))
    x=A(a).union(A(b))
    check(D(x).overlaps(-A(t)))
    print("  |delta|",t,"x",x.str(30),"accuracy",x.rel_accuracy_bits())
for bits in (256,512):
    ctx.prec=bits
    count=0
    print("bits",bits)
    for i in [Q(j,257) for j in range(1,257)]+[Q(1,2**70),1-Q(1,2**70)]:
        x=A(i)
        b=A(7)/3
        s=x*b
        M=(b+2*s)/4
        j=s**3/(4*(b-s))
        k=-M**2/j
        y=D(x)
        tight(k,y+1)
        tight(y,-(1+3*x)/(4*x**3))
        check(k<0 and y < -1)
        check(y.overlaps(A(D(i))))
        tight(2-(1-x)*(1+2*x)**2,(1+x)*(2*x-1)**2)
        check(2*x/(1+2*x)<A(2)/3)
        w=1+x
        r=4*(3*w**2+1)/(9*w**2*(w**2-1))
        tight(-r**4/16,-(r**2/4)**2)
        check(-r**4/16<0)
        t=1+3*x
        scale=3*t*t+1
        M=9*t/scale
        ma=-(3*t*t-9*t+4)/(2*scale)
        mb=(3*t*t+9*t+4)/(2*scale)
        sep=4/(t*(t*t-1))
        mid=(ma-mb)*sep/(2*M)
        central=ma*(sep/2-mid)**2+mb*(-sep/2-mid)**2
        tight(ma+mb,M)
        tight(central,ma*mb*sep**2/M)
        apparent=scale*(3*t*t-9*t+4)*(3*t*t+9*t+4)/(27*t*t*(t*t-1)**2)
        tight(apparent,-scale**3*M*central/108)
        check((apparent<0 and ma>0) or (apparent>0 and ma<0))
        X=A(2)/3
        Y=1-X
        c=x/2
        d=-x/3
        v=(x+1)/6
        C=(X*c)**2+(Y*d)**2
        p=3/(128*X*Y*v**5)*(-50*C*y)*v**4
        tight(p,-75*C*y/(64*X*Y*v))
        check(p>75*C/(64*X*Y*v))
        therm(X,c,Y,d,v)
        therm(X,A(0),Y,A(0),v)
    for t in (Q(500),Q(327,10),Q(16),Q(24,10),Q(28),Q(14),Q(2),Q(85),Q(32),Q(3),
              Q(273,10),Q(136,10),Q(19,10),Q(851,10),Q(319,10),Q(31,10),Q(792,10),Q(53),Q(225)):
        cutoff(t)
    if count!=8036: raise ValueError("coverage")
    print("PASS",count,"checks at",bits)
