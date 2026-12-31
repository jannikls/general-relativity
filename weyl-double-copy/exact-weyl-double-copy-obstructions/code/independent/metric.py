"""Coordinate computation from the first kind Christoffel symbols. No certificate modules."""
from sympy import *
from itertools import combinations, product
from functools import lru_cache
I4=range(4)
ij=list(combinations(I4,2))
tri=list(combinations(I4,3))
r,u,v,z,b,m,t=symbols('r u v z b m t')
def reduceq(f):
    return factor(cancel(f))
def zero(f):
    e=reduceq(f)
    assert e==0,e
def match(lhs,rhs):
    assert len(lhs)==len(rhs)
    for a,c in zip(lhs,rhs):zero(a-c)
def wedge(x,y):return x*y.T-y*x.T
def calc(X,legs,expect,Ric,adjust=lambda f:f):
    l,n,d,e=legs
    g=d*e.T+e*d.T-l*n.T-n*l.T
    h=g.inv().applyfunc(reduceq)
    @lru_cache(None)
    def ch(i,j):return Matrix([(diff(g[i,k],X[j])+diff(g[j,k],X[i])-diff(g[i,j],X[k]))/2 for k in I4])
    @lru_cache(None)
    def dot(i,j,k,w):return (ch(i,j).T*h*ch(k,w))[0]
    def second(i,j,k,w):return diff(g[i,j],X[k],X[w])
    @lru_cache(None)
    def R(i,j,k,w):
        if i==j or k==w:return S.Zero
        if i>j:return -R(j,i,k,w)
        if k>w:return -R(i,j,w,k)
        if (i,j)>(k,w):return R(k,w,i,j)
        return reduceq((second(i,w,j,k)+second(j,k,i,w)-second(i,k,j,w)-second(j,w,i,k))/2+dot(i,w,j,k)-dot(i,k,j,w))
    for j,w in product(I4,repeat=2):
        zero(adjust(sum(h[i,k]*R(i,j,k,w) for i,k in product(I4,repeat=2) if h[i,k]!=0)-Ric.get((j,w),0)))
    # Curvature sectional value on a null two-plane parametrized by t.
    a=h*(l+t*e); c=h*(d+t*n)
    for f in [a.T*g*a,c.T*g*c,c.T*g*a]:zero(f[0])
    B=wedge(a,c).applyfunc(reduceq)
    pol=Poly(expand(sum(B[i,j]*B[k,w]*R(i,j,k,w) for i,j in ij for k,w in ij)),t)
    C=[reduceq(pol.nth(i)) for i in range(5)]
    for i in range(5):zero(adjust(C[i]-expect[i]))
    print('Ricci 16/16 and sectional polynomial 5/5',C)
    # Check that evaluating the 2-form on this plane returns the input polynomial.
    def form(f):
        Q=f[2]*wedge(l,d)-f[0]*wedge(n,e)+f[1]*(wedge(d,e)-wedge(l,n))/2
        zero((a.T*Q*c)[0]-sum(term*t**i for i,term in enumerate(f)))
        return Q
    return form
def curl(X,Q):
    # use the inverse skew form on the density dual
    star=Matrix(4,4,lambda i,j:sum(LeviCivita(i,j,k,w)*Q[k,w] for k,w in ij))
    rhs=Matrix([sum(diff(star[i,j],X[i]) for i in I4) for j in I4])
    pf=Q[0,1]*Q[2,3]-Q[0,2]*Q[1,3]+Q[0,3]*Q[1,2]
    return (-Q*rhs/pf).applyfunc(reduceq)
def ext(X,Q):return [diff(Q[i,j],X[k])+diff(Q[j,k],X[i])+diff(Q[k,i],X[j]) for i,j,k in tri]
def dd(X,w,i,j):return reduceq(diff(w[j],X[i])-diff(w[i],X[j]))
E=[eye(4)[:,i] for i in I4]
du,dv,dz,db=E;X=[u,v,z,b]
H=v*(z+b)+z*b**3+b*z**3
print('Kundt III')
F=calc(X,[du,dv+H*du+b**2*dz+z**2*db,dz,db],[0,0,0,-4,2*b*(3*z-b)],{})
B=F([0,1,-b*(3*z-b)/2])
w=curl(X,B)
match([dd(X,w,i,j) for i,j in ij],[0,-1,0,0,0,0])
f=Function('h')(*X)
match(curl(X,f*B),[w[i]-diff(f,X[i])/f for i in I4])
print('all curls invariant under unrestricted rescaling, uz = -1')
print('plane wave')
F=calc(X,[du,dv+(u*z**2+u*b**2)*du,dz,db],[0,0,0,0,2*u],{})
match(ext(X,F([0,0,1])),[0]*4)
print('null Killing')
x=(z+b)/2
M=Function('M')(u,z,b);Q=diff(M,z)
sig=8*x**2*diff(Q,z)/3+2*x*Q
eq=4*x*diff(Q,b)+Q+diff(M,b)
c=1/(sqrt(2)*x**Rational(1,4))
C2=3/(4*x**Rational(3,2))
F=calc(X,[x*du,dv+M*du,c*dz,c*db],[0,0,C2,0,C2*sig/x],{(0,0):sqrt(x)*eq})
zero(diff(sig,b)-3*sig/(4*x)+Q/2-2*x*diff(eq,z)/3)
a,h,Y=[Function(n)(*X) for n in ('a','h','Y')]
match(ext(X,F([0,-2*a/x,h/(x*c)])),[a.diff(z)-h.diff(v),a.diff(b),h.diff(b)-a.diff(u)*c*c/x,-a.diff(v)*c*c/x])
match(ext(X,F([-Y/c,0,-Y*sig/(x*c)])),[sig*Y.diff(v),Y.diff(u)-M*Y.diff(v),-diff(sig*Y,b)-diff(M*Y,z),-Y.diff(z)])
beta=Symbol('beta');h=Function('h')(z)
w=h-2*beta/sqrt(x)
Sg=-x**Rational(3,2)*w**2/2
Q0=3*Sg/(2*x)-2*Sg.diff(b)
zero(Q0-beta*w)
zero((8*x*x*Q0.diff(z)/3+2*x*Q0-Sg)/sqrt(x)-(8*beta*h.diff(z)*x**Rational(3,2)/3+h*h*x/2-2*beta**2/3))
q,y=Function('q')(b),Function('y')(b)
J=1+4*x*y/3
Q0=q*sqrt(J)/x**2
zero((3/(4*x)+y)*(8*x*x*Q0.diff(z)/3+2*x*Q0)+Q0/2)
test=reduceq((4*x*Q0.diff(z,b)+3*Q0.diff(b)+Q0.diff(z))*x**3*J**Rational(3,2))
zero(test-(2*q+(4*q*y-q.diff(b))*x+(4*q*y*y+2*q*y.diff(b)-4*q.diff(b)*y)*x*x/3))
zero(test-2*x*test.diff(z)+2*x*x*test.diff(z,2)-2*q)
print('both NK exterior systems, aligned powers and crossed constant 2q OK')
print('RT')
dr,du,dz,db=E; X=[r,u,z,b]
P,K=[Function(n)(u,z,b) for n in ('P','K')]
L=log(P);U=L.diff(u);H=K/2-r*U-m/r
A=P*K.diff(z);a=(P*A).diff(z)/2;c=-P**2*diff(P.diff(z,z)/P,u)
C=[0,0,-6*m/r**3,2*A/r**2,a/r**2+c/r]
legs=[du,dr+H*du,r*dz/P,r*db/P]
def on(f):return sympify(f).subs(K,2*P**2*L.diff(z,b)).doit()
F=calc(X,legs,C,{(1,1):(P**2*K.diff(z,b)+6*m*U)/r**2},on)
B,D=[Function(n)(*X) for n in ('B','D')]
match(ext(X,F([0,B,D]))[:3],[(r*D).diff(r)/P+B.diff(z)/2,B.diff(b)/2,(r*r*B).diff(r)/(2*P**2)])
h=Function('h')(u,b)
U0=(2*h*L.diff(b)-h.diff(b))/(6*m)
zero(6*m*(U0.diff(z,z)+2*L.diff(z)*U0.diff(z))-h*diff(2*P**2*L.diff(z,b),z)/P**2)
A,a,c,X0=[Function(n)(u,z,b) for n in ('A','a','c','X')]
J=c+A*A/(6*m)
B=F([C[2],2*A/r**2,a/r**2+c/r])
zero((curl(X,B)[0]+a/(r*(a+r*J))).subs(a,(P*A).diff(z)/2))
poly=Poly(cancel(r**5*ext(X,X0*(J+a/r)*B)[1]),r)
match([poly.nth(0),poly.nth(1)],[24*m*m*X0*a/P,9*m*X0*(2*m*J-K*a)/P])
print('RT aligned, differentiated vacuum, companion radial log and two lowest coefficients OK')
for mass in [0,1]:
    def ev(f):return reduceq(sympify(f).subs({m:mass,K:-3*(z+b),P:(z+b)**Rational(3,2)}).doit())
    Q=F(C[2:]) if mass else F([0,C[3],C[4]])
    w=curl(X,Q.applyfunc(ev))
    d=dd(X,w,0,1+mass)
    zero(d-(15/(2*(r*(z+b)-3)**2) if mass else -3*(z+b)/(2*r*r)))
    print('RT mass',mass,'component',d)
print('PASS')
