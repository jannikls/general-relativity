"""Kerr and static checks including the two transmission limits.
Exact polynomial and rational checks in the ingoing Kerr chart.
NP vacuum curvature identities are the differential input to separation.
No fitted or floating coefficients. Run with python3 -B.
"""
if not __debug__: raise SystemExit("Unoptimized Python required")
import sympy as S
from sympy import I,Matrix,diff,factor,sqrt
from itertools import product
from functools import lru_cache

v,r,y,phi,a,M,m,w,lam = S.symbols("v r y phi a M m w lambda", real=True)
X=(v,r,y,phi)
B=1-y*y
D=r*r-2*M*r+a*a
H=r*r+a*a*y*y
K=(r*r+a*a)*w-a*m
F=2*M*r/H
g=Matrix([[F-1,1,0,-a*B*F],[1,0,0,-a*B],[0,0,H/B,0],
          [-a*B*F,-a*B,0,B*(r*r+a*a+a*a*B*F)]])
gi=Matrix([[a*a*B,r*r+a*a,0,a],[r*r+a*a,D,0,a],[0,0,B,0],[a,a,0,1/B]])/H
ix=range(4)
def zero(z,label):
    val=S.expand(S.together(z).as_numer_denom()[0])
    if val!=0 and S.cancel(val)!=0:
        raise ArithmeticError((label,factor(val)))
def checkmat(A,label):
    for e in A:zero(e,label)

@lru_cache(None)
def low(i,j,k):
    return factor((diff(g[i,j],X[k])+diff(g[i,k],X[j])-diff(g[j,k],X[i]))/2)
@lru_cache(None)
def G(i,j,k):
    return factor(sum(gi[i,b]*low(b,j,k) for b in ix))
@lru_cache(None)
def curvature(i,j,k,l):
    return S.cancel(S.together(diff(low(i,l,j),X[k])-diff(low(i,k,j),X[l])
        +sum(low(b,i,l)*G(b,j,k)-low(b,i,k)*G(b,j,l) for b in ix)))

T=sqrt(2*B)
p=r+I*a*y
pb=r-I*a*y
ell=Matrix([2*(r*r+a*a)/D,1,0,2*a/D])
n=Matrix([0,-D/(2*H),0,0])
m0=Matrix([I*a*B,0,-B,I])/(T*p)
mb=Matrix([-I*a*B,0,-B,-I])/(T*pb)
def cov(A,C,U):
    # g(A,nabla_U C)
    return S.together(sum(A[i]*U[j]*sum(g[i,k]*diff(C[k],X[j])+low(i,j,k)*C[k]
                      for k in ix) for i in ix for j in ix if U[j]!=0 and A[i]!=0))
rho=-1/pb
rhob=-1/p
mu=rho*D/(2*H)
mub=rhob*D/(2*H)
tau=-I*a*B/(H*T)
pi=I*a*rho**2*B/T
beta=-rhob*y/(2*T)
betab=-rho*y/(2*T)
pib=-I*a*rhob**2*B/T
alpha=pi-betab
alphab=pib-beta
gamma=mu+(r-M)/(2*H)
gammab=mub+(r-M)/(2*H)
psi=-M/pb**3
def raw():
    checkmat(g*gi-S.eye(4),"inverse")
    A=Matrix.hstack(ell,n,m0,mb)
    checkmat(A.T*g*A-Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]]),"frame")
    for j in ix:
        for l in range(j,4):
            zero(sum(diff(G(i,j,l),X[i])-diff(G(i,i,j),X[l])+
                     sum(G(i,i,b)*G(b,j,l)-G(i,l,b)*G(b,i,j) for b in ix)
                     for i in ix),"Ricci")
    print("PASS ingoing Kerr inverse, Gram and all ten Ricci components",flush=True)
    for i,(U,z) in enumerate([(ell,0),(n,gamma),(m0,beta),(mb,alpha)]):
        zero((cov(mb,m0,U)-cov(n,ell,U))/2-z,("diagonal",i))
    for j,(A,C,U,z) in enumerate([(m0,ell,mb,-rho),(m0,ell,n,-tau),(mb,n,ell,pi),
                          (mb,n,m0,mu),(m0,ell,ell,0),(m0,ell,m0,0),(mb,n,n,0),(mb,n,mb,0)]):
        zero(cov(A,C,U)-z,("spin",j))
    print("PASS twelve NP coefficients",flush=True)
    pairs=[(i,j) for i in ix for j in ix if i<j]
    R=Matrix(6,6,lambda i,j:curvature(*pairs[i],*pairs[j]))
    def wedge(U,V):
        return Matrix([factor(U[i]*V[j]-U[j]*V[i]) for i,j in pairs])
    for u,b,c,d,z in [(ell,m0,ell,m0,0),(ell,n,ell,m0,0),(ell,m0,mb,n,psi),
                      (ell,n,mb,n,0),(n,mb,n,mb,0)]:
        zero((wedge(u,b).T*R*wedge(c,d))[0]-z,"Weyl")
    print("PASS five principal curvature projections",flush=True)

# Product of first-order differential operators on an arbitrary Fourier jet.
def op(U,b):
    return (U[1],U[2],b+I*(m*U[3]-w*U[0]))
def compose(A,C,f):
    u,v,z=A
    p,q,h=C
    def act(a):return u*diff(a,r)+v*diff(a,y)+z*a
    g=p*diff(f,r)+q*diff(f,y)+h*f
    return [u*p*f,(u*q+v*p)*f,v*q*f,act(p*f)+u*g,act(q*f)+v*g,act(g)]
def separation():
    for s in (2,-2):
        if s==2:
            A=op(ell,-4*rho-rhob); C=op(n,mu-4*gamma)
            U=op(m0,pib-alphab-3*beta-4*tau); V=op(mb,pi-4*alpha)
            f=S.Integer(1)
        else:
            A=op(n,3*gamma-gammab+4*mu+mub); C=op(ell,-rho)
            U=op(mb,tau+betab+3*alpha+4*pi); V=op(m0,-tau+4*beta)
            f=rho**4
        # Two linearized Bianchi identities have the same intermediate
        # curvature jet. Verify cancellation before using the shear identity.
        if s==2:
            J=op(m0,-4*tau-2*beta); L=op(ell,-4*rho)
        else:
            J=op(mb,4*pi+2*alpha); L=op(n,4*mu+2*gamma)
        for h1,h2 in zip(compose(A,J,S.Integer(1)),compose(U,L,S.Integer(1))):
            zero(h1-h2,("middle Weyl",s))
        lhs=compose(A,C,f)
        rhs=compose(U,V,f)
        lhs[5]-=3*psi*f
        ang=(a*w*y)**2-2*a*w*s*y+s-(m+s*y)**2/B-a*a*w*w+2*a*m*w
        # A_s=lambda_s-c^2+2mc

        expected=[D,0,B,(s+1)*diff(D,r)-2*I*K,-2*y,
                  (4*s-2)*I*w*r-2*I*s*diff(D,r)*K/D+ang]
        for j in range(6):
            zero(-2*H*(lhs[j]-rhs[j])/f-expected[j],("NP separation",s,j))
        # R = exp(-i Phi) u = exp(i Phi) f_rad, Phi'=K/Delta
        Vbl=(K**2-I*s*diff(D,r)*K)/D+4*I*s*w*r-lam
        for sign in (-1,1):
            t=sign*I*K/D
            q=D*(diff(t,r)+t*t)+(s+1)*diff(D,r)*t+Vbl
            target=(4*s+2*sign)*I*w*r-lam+(sign-1)*I*s*diff(D,r)*K/D
            zero(q-target,"radial gauge")
        print("PASS NP factorization -> separated radial and angular operators, s =",s,flush=True)

def scattering():
    y0=S.Function("f")(r)
    def L(z,s):
        return D*diff(z,r,2)+((s+1)*diff(D,r)+2*I*K)*diff(z,r)+((4*s+2)*I*w*r-lam+(s+2))*z
    zero(diff(L(y0,-2),r,4)-L(diff(y0,r,4),2),"TS fourth derivative")
    def bl(z,s):
        return (D*diff(z,r,2)+(s+1)*diff(D,r)*diff(z,r)
                +((K**2-I*s*diff(D,r)*K)/D+4*I*s*w*r-lam+(s+2))*z)
    zero(bl(D**2*y0,-2)-D**2*bl(y0,2).xreplace({I:-I}),"conjugate spin flip")
    g0=S.Function("g")(r)
    W=(y0*diff(g0,r)-g0*diff(y0,r))/D
    zero(diff(W,r)-(y0*bl(g0,-2)-g0*bl(y0,-2))/D**2,"Wronskian")
    x,b,d=S.symbols("x b d",positive=True,real=True)
    k=w*x*(2*b+d*x)
    h=-((lam+2+2*I*w*b)*(lam+6*I*w*b)+6*I*w*d)/2
    P=x*(x-1)
    f=1+(lam+6*I*w*b)*x+h*x**2*S.log(x)
    Lf=P*diff(f,x,2)+(-diff(P,x)+2*I*k)*diff(f,x)+(-6*I*w*(b+d*x)-lam)*f
    for j in (0,1):zero(Lf.expand().coeff(x,j),"resonant obstruction")
    zero(diff(f,x,4)*x*x+2*h,"leading pole")
    # At synchronization c(m-c)=w^2 b^2 and c^2=w^2 b(b+d).
    z=w*w*b*b
    C2=lam**2*(lam+2)**2+8*lam*(5*lam+6)*z+96*lam*w*w*b*(b+d)+144*z*z+144*w*w*(b+d/2)**2
    zero(4*h*S.conjugate(h)-C2,"TS norm")
    print("PASS fourth derivative TS intertwiner, adjoint, current, resonance and norm",flush=True)
    for l in (2,3):
        Y=1 if l==2 else 1-2*x
        t=1-x
        if l==2:
            Z=1/x**2+6/x-1/t**2-6/t-12*S.log(x/t)+7
        else:
            Z=1/x**2+12/x+1/t**2+12/t-60*Y*S.log(x/t)-120+107*Y
        for s in (2,-2):
            A=Y if s==2 else P**2*Y
            T=Z if s==2 else P**2*(Z+(11 if l==2 else 23)*Y)
            for q in (A,T):
                zero(P*diff(q,x,2)+(s+1)*diff(P,x)*diff(q,x)-
                     (l*(l+1)-s*(s+1))*q,"static solution")
            parity=(-1)**l
            coeff={(2,2):14,(2,-2):36,(3,2):-214,(3,-2):-260}[l,s]
            zero(S.expand_log(T.subs(x,t)+parity*T-coeff*A,force=True),"reflection")
    print("PASS four static complete connection matrices",flush=True)

def transmission():
    x,d,k,z=S.symbols("x d k z",real=True)
    p=x*(x-1)
    rp,rm=1+d/2,1-d/2
    rr=rm+d*x
    Bp,Bm=4*rp/d,4*rm/d
    D0=(rr**2+rp*rm)/d
    for l in (2,3):
        e=(-1)**l
        Y=p**2*(1 if l==2 else 1-2*x)
        L=l*(l+1)-2
        h=-L*(L+2)//2
        # Coefficient of i omega in the event-to-inner outgoing amplitude.
        source=S.cancel((2*D0*diff(Y,x)-6*rr*Y)*Y/p**2)
        R1=S.cancel(e*S.integrate(source,(x,0,1))/2)
        zero(R1-S.Rational(2*e,h),"Green identity integral")
        # CH exponent-zero Frobenius coefficient at n=2 and its residue.
        c1=(L+6*z*rm)/(1+Bm*z)
        c2=(((-2+4*z*rm)-6*z*rm-L)*c1-6*z*d)/(-2*Bm*z)
        residue=S.cancel(z*c2).subs(z,0)
        zero(residue+h/Bm,"O residue")
        T=e-R1*residue
        zero(T-e/rm,"axis T-")
        def falling(t):return t*(t-1)*(t-2)*(t-3)
        Pe=diff(falling(2-Bp*z),z).subs(z,0)
        Pc=diff(falling(2+Bm*z),z).subs(z,0)
        zero(T*Pc/Pe+e/rp,"axis T+")
        Rplus=S.cancel(R1*residue*diff(Y,x,4).subs(x,0)/Pe)
        zero(Rplus-e*2*h/(Bp*Bm),"axis reflection residue")
        print("PASS m=0 l",l,"R-' wrt i omega",R1,"lim i omega R+",S.factor(Rplus))
        for s in (-2,2):
            # Terminating Gauss polynomial in 1-x. k is constant at omega=0.
            n=l+s
            c=1-s-2*I*k
            Q=sum(S.rf(-n,j)*S.rf(l-s+1,j)*(1-x)**j/
                  (S.rf(c,j)*S.factorial(j)) for j in range(n+1))
            # Remove x^(-s+2ik)(1-x)^(-s-2ik) by logarithmic differentiation.
            g=(-s+2*I*k)/x-(-s-2*I*k)/(1-x)
            zero(p*(diff(Q,x,2)+2*g*diff(Q,x)+(diff(g,x)+g*g)*Q)
                 +((s+1)*diff(p,x)+2*I*k)*(diff(Q,x)+g*Q)
                 -(l*(l+1)-s*(s+1))*Q,"ingoing Gauss solution")
            C=S.cancel(S.rf(-l-2*I*k,n)/S.rf(c,n))
            zero(Q.subs(x,0)-C,"zero frequency connection")
            zero(C*C.subs(k,-k)-1,"unit modulus")
    print("PASS m!=0 Gauss identities for both degrees and signs, unit transmission")
    t=S.symbols('t',positive=True)
    b=2*t/(1+t*t)
    zero((1-b*b)-((1-t*t)/(1+t*t))**2,"compactification")
    zero((1+t*t)/2-1/rp.subs(d,2*(1-t*t)/(1+t*t)),"plus bound")

def generators():
    # Hamiltonian on the incoming sheet, p_V=-1,p_phi=0. Check the
    # rationalized root and that the second sheet's generator is null.
    R,A,B,P=S.symbols("R A B P",real=True)
    C=R**2+A**2
    D=C-2*R
    Y=A**2*B+P**2
    pr=Y/(C+sqrt(C*C-D*Y))
    zero(D*pr**2-2*C*pr+Y,"transverse ray")
    h1,h2,F,l,b,c=S.symbols('h1 h2 F l b c')
    H=Matrix([[h1,l],[l,h2]])
    shift=Matrix([b,c])
    G=S.zeros(4)
    G[2:,2:]=H
    G[2:,0]=H*shift
    G[0,2:]=(H*shift).T
    G[0,0]=(shift.T*H*shift)[0]
    G[0,1]=G[1,0]=-F
    inv=G.inv()
    zero(inv[0,0],"u null");zero(inv[1,1],"v null")
    zero(inv[0,1]+1/F,"lapse")
    print("PASS transverse Kerr ray and double-null inverse metric")

if __name__=="__main__":
    raw()
    separation()
    scattering()
    transmission()
    generators()
