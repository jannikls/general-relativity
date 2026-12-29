import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Coordinate calculation. Coordinates t,r,cos(theta),phi. D=d/dlog(r/(-t)).
Htt=a²H, Hrr=b²H, Htr=abF, angular trace K. Y=P_2.
W=physical radial rapidity increment in perturbed coframe
a(1-HY/2)dt, b(1+HY/2)dr+aFYdt. dlnrho=L, u_mu angular=r V dY.
d=8pi r^2 rho. Units G=c=1. Time weights stripped at T=-t=1.
"""
import sympy as S
from itertools import product
a,b,r,t,m,q,s,d,v=S.symbols('a b r T m q s d v')
A,B,D,H,F,K,L,W,V=S.symbols('A B D H F K L W V')
A1,B1,J,h,f,k,l,w,u=S.symbols('A1 B1 J h f k l w u')
hh,ff,kk=S.symbols('hh ff kk')
g=1/(1-v*v)
Y=(3*m*m-1)/2
Z=1-m*m
idx=range(4)
bg={a:a*A,b:b*B,A:A1,B:B1,d:d*D,v:J}
lin={H:h,F:f,K:k,L:l,W:w,V:u,h:hh,f:ff,k:kk}
def diff(e,i):
    if not e or i==3:return S.S.Zero
    if i==2:return e.diff(m)
    y=sum(val*e.diff(x) for x,val in bg.items() if e.has(x))
    y+=sum((val+(s*x if i==0 else 0))*e.diff(x) for x,val in lin.items() if e.has(x))
    return y/t-e.diff(t) if i==0 else y/r+e.diff(r)
M=S.diag(-a*a,b*b,r*r/Z,r*r*Z)
N=S.diag(a*a*H,b*b*H,r*r*K/Z,r*r*Z*K)*Y
N[0,1]=N[1,0]=a*b*F*Y
I=M.inv(); O=-I*N*I
def gamma(X):
    return {(i,j,k):(diff(X[i,k],j)+diff(X[i,j],k)-diff(X[j,k],i))/2 for i,j,k in product(idx,repeat=3)}
def raise1(X,G):
    return {(i,j,k):sum(X[i,l]*G[l,j,k] for l in idx) for i,j,k in product(idx,repeat=3)}
G0,G1=gamma(M),gamma(N)
C=raise1(I,G0); C1=raise1(I,G1); C2=raise1(O,G0)
E={p:S.cancel(C1[p]+C2[p]) for p in C}
def ri(i,j,k,l):
    return (diff(C[i,l,j],k)-diff(C[i,k,j],l)+sum(C[i,k,p]*C[p,l,j]-C[i,l,p]*C[p,k,j] for p in idx),
            diff(E[i,l,j],k)-diff(E[i,k,j],l)+sum(C[i,k,p]*E[p,l,j]+E[i,k,p]*C[p,l,j]-C[i,l,p]*E[p,k,j]-E[i,l,p]*C[p,k,j] for p in idx))
def ric(i,j,n):
    return S.cancel(sum(ri(k,i,k,j)[n] for k in idx))
U=S.Matrix([-a,b*v,0,0]); U1=S.Matrix([a*Y*(H/2+v*F-v*W),b*Y*(W+v*H/2),r*V*3*m/S.sqrt(g),0])
T0=d/r**2*((1+q)*g*U*U.T+q*M)
T1=d/r**2*((1+q)*g*(U*U1.T+U1*U.T)+q*N)+L*Y*T0
def divergence(X,dx):
    R=I*X; P=I*dx+O*X
    for j in idx:
        yield S.factor((sum(diff(P[i,j],i) for i in idx)+sum(C[i,i,p]*P[p,j]+E[i,i,p]*R[p,j]-C[p,i,j]*P[i,p]-E[p,i,j]*R[i,p] for i,p in product(idx,repeat=2))).subs(t,1))
def simple(x):return S.cancel(x.subs(t,1))
    
def run():
    R0=S.Matrix(4,4,lambda i,j:ric(i,j,0))
    R1=S.Matrix(4,4,lambda i,j:ric(i,j,1))
    G=R0-M*(I*R0).trace()/2
    P=R1-N*(I*R0).trace()/2-M*((I*R1+O*R0).trace())/2
    assert S.simplify((2*U.T*I*U1+U.T*O*U)[0])==0
    scale=[a,b,r,r]
    for i in idx:
        for j in range(i,4):
            fac=r*r/(scale[i]*scale[j])
            print('G',i,j,simple(G[i,j]*fac),'T',simple(T0[i,j]*fac))
            fac*=S.Integer(1)/(3*m if j==2 and i<2 else Y if i<2 else 1)
            print('P',i,j,(simple(P[i,j]*fac) if i<2 else S.expand((P[i,j]*fac).subs({t:1,m:0}))),'T',simple(T1[i,j]*fac))
    for j,val in enumerate(divergence(T0,T1)):
        print('Euler',j,S.factor(val*r**3/d/(3*m if j==2 else Y)))
    # Difference of orthonormal angular sectional curvatures kills all Ricci
    # subtractions for a null radial pair. Background isotropy kills frame variations.
    for sign in (-1,1):
        null=[1/a,sign/b]
        y=0
        for i,j in product(range(2),repeat=2):
            for l,weight in [(2,Z),(3,-1/Z)]:
                y+=null[i]*null[j]*weight*sum(M[i,p]*ri(p,l,j,l)[1]+N[i,p]*ri(p,l,j,l)[0] for p in idx)
        print('extreme',sign,simple(y/4/r**2))
if __name__=='__main__':run()
