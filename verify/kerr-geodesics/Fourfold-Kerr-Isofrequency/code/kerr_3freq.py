"""Bound Kerr timelike geodesics. M=1. x=sgn(Lz) sin(theta_min)."""
if not __debug__:
    raise RuntimeError("Run without -O")
import numpy as np
from scipy import special as sp
from mpmath import mp

def constants(a,p,e,x,sqrt):
    z=1-x*x
    A,B=p/(1-e),p/(1+e)
    def row(r):
        c=r*r+a*a*z
        return (r*r+a*a)*c+2*r*a*a*x*x, 2*r*a*x,c-2*r,(r*r-2*r+a*a)*c
    f,g,h,d=row(B)
    # divided difference at A,B
    s=A+B
    F=s*(A*A+B*B+a*a*(1+z))+2*a*a*x*x
    G=2*a*x
    H=s-2
    D=F-2*(s*s-A*B+a*a)
    u,v,w=H*d-h*D,G*d-g*D,F*d-f*D
    k=w/(v-sqrt(v*v+u*w))  # l/E
    E=sqrt(d/(f-2*g*k-h*k*k))
    l=k*E
    L=x*l
    b=(1-E)*(1+E)
    Q=z*(l*l+a*a*b)
    S=2/b-A-B
    C=(S+sqrt(S*S-4*a*a*Q/(A*B*b)))/2
    return E,L,Q,A,B,C,S-C,l

def celpi(n,m):
    c=np.sqrt(1-m)
    d=np.sqrt(1-n)
    b=1/d
    f=g=1.
    for _ in range(8):
        t=c*g/d
        b,f=2*(b+f*t),f+b/d
        d=d+t
        c,g=2*np.sqrt(c*g),c+g
    return np.pi/2*(g*f+b)/(g*(g+d))

def orbit(a,p,e,x,high=True):
    """Return Omega, Upsilon, Gamma, (E,Lz,Q), (ra,rp,r3,r4). Scalar mp or batched SciPy."""
    if isinstance(high,tuple):
        sqrt,pi,K,P,Ek=high
        high=False
    elif high:
        a,p,e,x=map(mp.mpf,(a,p,e,x))
        sqrt,pi,K,P,Ek=mp.sqrt,mp.pi,mp.ellipk,mp.ellippi,mp.ellipe
    else:
        sqrt,pi=np.sqrt,np.pi
        K=lambda m:sp.elliprf(0.,1-m,1.)
        P=celpi
        Ek=lambda m:K(m)-m*sp.elliprd(0.,1-m,1.)/3
    E,L,Q,A,B,C,D,l=constants(a,p,e,x,sqrt)
    if high:
        assert 0<E<1 and A>=B>C>D-10*mp.eps and B>1+sqrt(1-a*a) and l>0 and 0<abs(x)<=1
    z=1-x*x
    b=(1-E)*(1+E)
    W=l*l+a*a*b
    t=a*a*b*z/W
    h=(A-B)/(A-C)
    m=h*(C-D)/(B-D)
    Ur=pi*sqrt(b*(A-C)*(B-D))/(2*K(m))
    Ut=pi*sqrt(W)/(2*K(t))
    def avg(n):
        return P(n,m)/K(m)
    U=avg(h)
    V=1 if high and h==0 else U+(h*Ek(m)/K(m)+m-h+(h*h-m)*U)/(2*(m-h)*(h-1))
    r=C+(B-C)*U
    r2=C*C+2*C*(B-C)*U+(B-C)**2*V
    def pole(q):
        n=h*(C-q)/(B-q)
        # <1/(r-q)>
        val=(1-(h-n)*(avg(n)-1)/n)/(B-q) if not high or n!=0 else (1-(h*(K(m)-Ek(m))/(m*K(m)) if m else h/2))/(B-q)
        return (2*E*q-a*L)*val
    rp,rm=1+sqrt(1-a*a),1-sqrt(1-a*a)
    plus,minus=pole(rp),pole(rm)
    Up=L*P(z,t)/K(t)+a*(plus-minus)/(rp-rm)
    zbar=z/2 if high and t==0 else z*(1-Ek(t)/K(t))/t
    gamma=E*(r2+2*r+a*a*zbar)+2*(rp*plus-rm*minus)/(rp-rm)
    # r(2Er-aL)/Delta = 2E + residues
    gamma+=4*E
    ups=(Ur,Ut,Up)
    return tuple(v/gamma for v in ups),ups,gamma,(E,L,Q),(A,B,C,D)

def differential(a,p,e,x,mino=False):
    """Arb D(frequencies)/D(E,Lz,Q), det, candidate null vector and its slope.

    Scalar decimals or Arb inputs. For regular rotating interior where
    elliptic derivative formulas and the first-two-row cross product apply.
    Set flint.ctx.dps before use. The cross product is a kernel vector
    only at a singularity. It is returned in the constants chart.
    """
    from certify import arb,arb_mat,col,jets
    o,u,_,c,_=jets(arb(a),[arb(t) for t in (p,e,x)],2)
    A=[t.d for t in (u if mino else o)]
    B=[t.d for t in c]
    def normal(r,s):
        return [r[i-2]*s[i-1]-r[i-1]*s[i-2] for i in range(3)]
    def raw(M):
        return arb_mat([[t.v for t in row] for row in M])
    def triple(M):
        return sum(a*b for a,b in zip(normal(*M[:2]),M[2]))
    n=normal(*A[:2])
    assert any(not t.v.contains(0) for t in n)
    H=raw(B)
    J=triple(A)/triple(B)
    v=H*col([t.v for t in n])
    return raw(A)*H.inv(),J.v,v,sum(t.v*d for t,d in zip(n,J.d))
