if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Exact identities for the logarithmic radial equation and the tail multiplier."""
from fractions import Fraction as F
import sympy as sp
__author__ = "Jannik Schilling"

def need(p):
    if not p:raise ValueError(sp.factor(p))

def check():
    def zero(p):
        if sp.cancel(p)!=0:raise ValueError(sp.factor(p))
    u,b,c,m,x,a,s,g,v,d,lam=sp.symbols('u b c m x a s g v d lam',real=True)
    r=1+b+u
    t=2*r-c
    h=u+2*b
    T=u/h
    delta=u*h
    w=s+sp.I*g
    a2=1-b*b-c
    A=r*r+a2
    D0=m*a-(2+2*b-c)*s
    J=(2*s*u-D0)/h
    hard=T*(2-T)/4
    mu=(1+d)*s*s-g*g
    K=A*w-a*m
    C=lam-2*sp.I*a2*s*g*v+mu*r*r+a2*w*w-2*a*m*w
    V=hard+T*(lam+d*s*s*r*r-(s*s-g*g)*t)-J**2+(g*t/h)**2
    D=T*s*(r*r+t+a2*v)+t*J/h
    zero(T*(C-K*K/delta)+hard-V+2*sp.I*g*D)
    dot=lambda expr:u*expr.diff(u)
    zero(dot(T)/2+T**2/4-hard)
    y,z=sp.symbols('y z')
    zero((a-(2-c)*x-(1-2*x)+(1-2*x)*y+x*(y*y+b*b)).subs({a:1-y,c:1-(1-y)**2-b*b}))
    # Differentiating the phase-factored logarithmic derivative.
    slope=z+T/2-sp.I*K/h
    dz=T*(C+2*sp.I*r*w)-(T-2*sp.I*K/h)*z-z*z
    zero(dot(slope)+dz+slope**2-V+2*sp.I*g*D)
    zero(dot(J)-T*(2*s-J))
    zero(dot(J)- (4*s*b+D0)*u/h**2)
    zero(dot(dot(dot(J)))-dot(J)*(1-6*T*(1-T)))
    print('PASS charged geometry, neutral potential, phase Riccati equation and radial current')
    N,P,B,j,Q,Q1,G,H,k,phi,phip=sp.symbols('N P B j Q Q1 G H k phi phip')
    # Q=V, G=-2 gamma D.
    flows={N:2*P,P:B+Q*N,B:2*Q*P+2*G*j,j:G*N,Q:Q1,phi:phip}
    deriv=lambda expr:sum(val*expr.diff(var) for var,val in flows.items())
    test=phi*(B-Q*N)+H*P+k*N
    zero(deriv(test)-(H+phip)*B-2*k*P-2*phi*G*j-((H-phip)*Q-phi*Q1)*N)
    zero(hard-dot(hard)-T**2*(3-2*T)/4)
    U=T*(lam+d*s*s*r*r-s*s*t)
    zero(U-dot(U)-T**2*(lam+s*s*(c-2+2*b+d*r*(2*(1-b)-r))))
    e=2*d/(1+d)
    C0=lam+(c-6)*s*s+sp.Rational(1,4)
    gain=(T**2*(C0+2*b*s*s+d*s*s*r*(2*(1-b)-r))+
          e*T*(C0-2*s*s*(r-1)+d*s*s*r*r)+d*(1-e)*s*s*T*(r*r+t))
    rest=2*b*T+2*e-2*d*b*(1-b)*r/h-d*(1-e)*c
    zero(gain-(T**2*(1+e)*C0+e*T*(1-T)*C0+T*s*s*rest))
    print('PASS virial identity, Hardy term and exact Coulomb cancellation')
    # Uniform numerical slack. Gamma <= 1.500000001e-6, sigma in [.28,1].
    R=8192
    loss=F(9,2)*(F(1,2*R)+F(11,10**9))+8*F('1.500000001e-6')**2*(R//2+8)**2+5*F(3,2)*7*3/(F('.28')*R**2)
    need(loss<F('.0011'))
    for X,a0,d0,sigma in [(76,32,'.039','.349'),(150,64,'.0198','.346')]:
        u=1+F('1.7')/X
        need(X/(X+F('1.2'))>F('.98'))
        need(F('.98')*F(sigma)**2*(F(d0)-2*u/X)-F(1,X**2)>F(1,a0**2))
        need(F(1,2)*(u+F(8,X))**2<1)
        need(F(11,4*X**2)+F('.101')*u*u/4+F('1e-8')<F(1,25))
        need(F(1,25)+(F('4e-6')*(a0//2+F(a0*a0,4*X)))**2<F(1,16)-F(1,4*X))
    print('PASS tail error < 0.0011 and exterior comparison for both radii')
if __name__=='__main__':check()
