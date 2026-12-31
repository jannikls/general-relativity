"""Exact geometric checks. Use coordinate Ricci, independent of the volume solver."""
from pathlib import Path
import sympy as s
import functools
from itertools import product
r,x,a,n=s.symbols('r x a n')
p=1-x*x;f=1-2/r
z,y=s.symbols('z y')
def pot(n,odd):
    return f*((2*n+2)/r**2-6/r**3) if odd else 2*f*(n*n*(n+1)*r**3+3*n*n*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
def zero(e):
    v=s.cancel(e)
    assert v==0,v
def gauge():
    V=pot(n,False); d=3/(n*r+3);L=2*n+2
    D=lambda e:f*e.diff(r)+y*e.diff(z)+(a*a+V)*z*e.diff(y)
    A=(6+3*n*r+n*(n+1)*r**2)/(r*r*(n*r+3))
    B=(n*r*r-3*n*r-3)/(r*(n*r+3))
    H=(r*(a*a+V/2)*z+B*y)/f
    J=a*(r*y+B*z)/f
    K=A*z+y
    zero(H-r*(D(K)/f+(r-3)/(r*(r-2))*K-(n+1)/(a*r*r)*J))
    T=r*a*z/(2*f)+y/(2*a);S=-r*y/(2*f);X=z/(2*r)
    test=[f*H-f*f.diff(r)*S-2*f*a*T-(r*V*z/2-f*d*y),
          f*H+f*f.diff(r)*S+2*f*D(S)-(-r*V*z/2-f*d*y),
          f*J+f*(a*S-D(T))+f*(a*d+V/(2*a))*z,
          K+2*f*S/r-L*X+d*f*z/r,
          r*r*a*X-f*T+f*y/(2*a), r*r*D(X)+f*S+f*z/2]
    for e in test:zero(e)
    zero((f*H).subs({r:2,y:a*z})-(2*a*a-a/2)*z)
    V=pot(n,True)
    h=(f*z+r*y)/2
    zero(a*r*z/2-D(h)/a+2*f*h/(r*a)+n*f*z/(a*r))
    F=n*(n+1)/3+3*f/(r*(n*r+3))
    zero(F*F-f*F.diff(r)-(n*(n+1)/3)**2-pot(n,True))
    zero(F*F+f*F.diff(r)-(n*(n+1)/3)**2-pot(n,False))
    print('PASS general n gauge map, horizon contraction, Darboux factorization',flush=True)
def vacuum(l,m,odd):
    # Derive the first variation of coordinate Ricci before substituting the radial solution.
    inds=range(4);q=s.diag(-f,f,r*r/p,r*r*p);qi=q.inv()
    N=(l*(l+1)-2)//2;V=pot(N,odd)
    def deriv(expr,k,wave):
        if k==0:return a*expr if wave else 0
        if k==3:return s.I*m*expr if wave else 0
        if k==2:return expr.diff(x)
        return f*expr.diff(r)+(y*expr.diff(z)+(a*a+V)*z*expr.diff(y) if wave else 0)
    @functools.cache
    def bg(l,i,j):
        d=lambda t,i,j:deriv(q[i,j],t,False)
        return s.cancel(qi[l,l]*(d(i,j,l)+d(j,i,l)-d(l,i,j))/2)
    P=s.legendre(l,x) if not m else 3*p
    grad=s.Matrix([P.diff(x),s.I*m*P]);vec=s.Matrix([grad[1]/p,-p*grad[0]]) if odd else grad
    h=s.zeros(4)
    if odd:
        h[0,2:]=(f*z+r*y)*vec.T/2;h[1,2:]=a*r*z*vec.T/2
        h[2:,0]=h[0,2:].T;h[2:,1]=h[1,2:].T
    else:
        A=(6+3*N*r+N*(N+1)*r**2)/(r*r*(N*r+3))
        B=(N*r*r-3*N*r-3)/(r*(N*r+3))
        h[0,0]=h[1,1]=(r*(a*a+V/2)*z+B*y)*P
        h[0,1]=h[1,0]=a*(r*y+B*z)*P
        h[2:,2:]=q[2:,2:]*(A*z+y)*P
    @functools.cache
    def dg(l,i,j):
        d=lambda t,i,j:deriv(h[i,j],t,True)
        return s.cancel(qi[l,l]*((d(i,j,l)+d(j,i,l)-d(l,i,j))/2-sum(h[l,k]*bg(k,i,j) for k in inds)))
    for i in inds:
        for j in range(i,4):
            t=sum(deriv(dg(k,i,j),k,True)-deriv(dg(k,k,i),j,True) for k in inds)
            u=sum(g(k,k,b)*h1(b,i,j)-g(k,j,b)*h1(b,i,k) for k,b in product(inds,inds) for g,h1 in [(bg,dg),(dg,bg)])
            zero(t+u)
    print('PASS all ten linear Ricci components',l,m,'B' if odd else 'Z',flush=True)
def twist():
    # Projector and reduction of the background twist equation to the odd potential
    for j in range(2,7):
        P=s.legendre(j,x);F=p*p*P.diff(x,2);mu=j*(j+1)-2
        zero(F.diff(x)+mu*p*P.diff(x))
        zero(p*p*(F.diff(x)/p).diff(x)+mu*F)
        zero(f*f.diff(r)/r-2*f*f/(r*r)-mu*f/(r*r)+pot(s.Rational(mu,2),True))
    # Derive the matrix-density variation, including both off-diagonal angular entries
    H,K,J,U,G,T,R=s.symbols('H K J U G T R')
    b=s.diag(-f,f,r*r/p);iv=b.inv()
    db=s.Matrix([[f*H,f*J,T],[f*J,f*K,-R],[T,-R,r*r*(U+G)/p]])
    Q=f*((s.trace(iv*db)/2-3*(U-G)/2)*iv-iv*db*iv)
    expected=s.Matrix([[U-(H+K)/2-2*G,J,p*T/r**2],[J,-U-(H+K)/2+2*G,p*R/r**2],
                       [p*T/r**2,p*R/r**2,f*p*((K-H)/2-2*U+G)/r**2]])
    for e in Q-expected:zero(e)
    print('PASS twist equation, angular eigenfunctions, all six inverse-density variations')
gauge();twist()
for l,m in [(2,0),(3,0),(2,2),(2,-2)]:
    for odd in [False,True]:vacuum(l,m,odd)
