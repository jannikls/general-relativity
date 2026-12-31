"""Independent identities, using a depressed cubic, polynomial nullspaces and directional derivatives."""
import sympy as s
from fractions import Fraction as Q
print("sympy",s.__version__)
def equal(a,b=0):
    d=s.cancel(a-b)
    if d!=0: raise ValueError(d)
x,y,p,q=s.symbols('x y p q')
def cubic(t): return t**3+p*t+q
D=x-y
# Use depressed cubic, reduced modulo the endpoint polynomial instead of individual roots.
t=s.Symbol('t')
P,Qy=cubic(x),cubic(y)
rho2=-4*P*Qy/D**4
z=s.cancel(-x-y+(P+Qy)/D**2)
N=3*t**2+p-(x-t)*(y-t)
equal(s.rem(s.cancel((N/D)**2-(z-t)**2-rho2).as_numer_denom()[0],cubic(t),t))
vol=s.resultant(cubic(t),N,t)/D**3
def met(a,b): return z.diff(a)*z.diff(b)+rho2.diff(a)*rho2.diff(b)/(4*rho2)
equal(P*met(x,x),vol)
equal(Qy*met(y,y),-vol)
equal(met(x,y))
print("endpoint remainder, resultant metric, orthogonality OK")
# Normalized m=2 solution in depressed coordinates, checked by applying the unconjugated Laplacian.
phi=rho2+(2*p*x*y+3*q*(x+y)-s.Rational(2,3)*p**2)/D**2
def dxpart(r):
    poly=cubic(r)
    return (poly*phi.diff(r)).diff(r)-2*poly*D.diff(r)*phi.diff(r)/D
equal(dxpart(x)-dxpart(y),D*phi)
equal(phi.xreplace({x:y,y:x}),phi)
print("explicit quadrupole normalized to rho^2; zero PDE and exchange defects")
# Solve for all symmetric numerators of bounded bidegree at once. No use of charpolys.
def nullity(m,L,a,b):
    f=(t-a)*(t-b)*(t+a+b)
    cap=2*L-(m+1)//2
    d=2*L+1
    def column(i,j):
        T=x**i*y**j+y**i*x**j
        def term(u):
            P=f.subs(t,u)
            e=D.diff(u)
            return (P*(D**2*T.diff(u,2)-2*d*e*D*T.diff(u)+d*(d+1)*T)
                    +P.diff(u)*D*(D*T.diff(u)-d*e*T))
        return s.Poly(4*(term(x)-term(y))+(4-m*m)*D**3*T,x,y).as_dict()
    cols=[column(i,j) for i in range(cap+1) for j in range(i+1)]
    rows=sorted(set().union(*cols))
    mat=s.polys.matrices.DomainMatrix.from_list([[int(c.get(r,0)) for c in cols] for r in rows],s.ZZ)
    n=len(cols)-mat.to_field().rank()
    equal(n,0 if m%2 else L-m+1)
    return n
for a,b in [(-1,0),(-5,1)]:
    for L in (2,3,4,5):
        print("roots",a,b,-a-b,"max ell",L,"nullities m=1..ell",[nullity(m,L,a,b) for m in range(1,L+1)])
# Period shift by direct quadrature along a rod endpoint using the potential gradients.
# chi on axis is any polynomial. In the limit rho->0 the singular coefficient of f_rho
# is 1-[(sgn(z-left)-sgn(z-right))/2]. Integrate on each interval, including unbalanced cases.
z=s.Symbol('z')
for count in [1,2,4,11]:
    knots=[s.Rational(3*i*i,count*count)-1 for i in range(count+1)]
    for chi in [7*z,(z+1)*(z-2)*(z**3+2)+5,(2*z-1)**6-4]:
        shift=-chi.subs(z,-2)
        for l,r in zip([-2]+knots,knots+[3]):
            mid=(l+r)/2
            azimuth=1-(s.sign(mid+1)-s.sign(mid-2))/2
            shift-=azimuth*(chi.subs(z,r)-chi.subs(z,l))
            if r<=2: equal(shift,-chi.subs(z,-1))
        equal(shift+chi.subs(z,3),chi.subs(z,2)-chi.subs(z,-1))
print("balanced/unbalanced axis polynomials over unequal partitions OK")
# Independent gradient and Hessian along fixed charge vectors
V,K,L,H,t=s.symbols('V K L H t')
h=s.Matrix([1,t,s.Rational(1,3),-t/2-t**3])
u=s.Matrix([1,1,-1,s.Rational(1,2)])
v=s.Matrix([-1,1,1,s.Rational(1,2)])
pair=s.Matrix([[0,0,0,2],[0,0,3,0],[0,-3,0,0],[-2,0,0,0]])/2
g=u.dot(pair*v)
theta=h.dot(pair*u)
equal(g,4);equal(theta,t**3-t);equal(h.dot(pair*(u+v)))
# Use the warp-factor form before clearing V denominators.
I=s.cancel(V*(L+K**2/V)**3-(V*H+3*K*L/2+K**3/V)**2)
symbols=V,K,L,H
values=dict(zip(symbols,h))
I0=s.factor(I.subs(values))
grad=s.Matrix([s.diff(I,z) for z in symbols]).subs(values)
m,n=[s.factor(j.dot(grad)/(4*I0)) for j in [u,v]]
J=s.factor(u.dot(s.hessian(I,symbols).subs(values)*v)/4)
M=s.factor(m+n)
mu=s.factor(m*n/M)
X=s.factor(M*theta/g)
A=s.factor(8*I0*mu**3*M/g**2)
def wall(expr): return s.factor(expr.subs(t,1))
j=wall(J/(I0*m*n))
drift=wall(s.diff(A,t)/A/s.diff(X,t))
equal(j,s.Rational(9,2));equal(drift+j,s.Rational(71,9))
equal(wall(A),s.Rational(64,2187))
equal(wall(-4*M*A/mu),-s.Rational(32,27))
print("masses",m,n,"J0",J,"I",I0)
print("A0, log derivative, X prime, metric, drift, total",wall(A),wall(A.diff(t)/A),wall(X.diff(t)),j,drift,j+drift)
E,d,r,C,B,G0,G1,G2,theta=s.symbols('E d r C B G0 G1 G2 theta')
G=G0+G1*(r-d)+G2*(r-d)**2
# Expand the equation of motion around d+E*C, include the unknown tide-vertex rescaling B.
U=(g/d-g/r)**2/(8*G)+B*E*r**2/2
force=s.diff(U,r).subs(r,d+E*C)
delta=s.solve(force.diff(E).subs(E,0),C)[0]
equal(delta,-4*B*G0*d**5/g**2)
print("d' pure for vertex B",delta)
sep=d+E*C
bps=s.solve((sep*(1-E*sep**2/8)-d).diff(E).subs(E,0),C)[0]
moment=M*sep**2/4-((n-m)*sep/2)**2/M
cm=s.factor(-moment.diff(E).subs({E:0,C:bps})/M**5)
equal(cm,-mu*d**4/(4*M**5))
factor=s.factor(4*mu/M)
equal(factor.subs(t,2),s.Rational(17,81))
print("BPS d'",bps,"t=2 ratio",factor.subs(t,2),"CM",cm.subs(d,M/X).subs(t,2))
# Exact triangle-inequality bounds, with actual decimal trials.
for mode in [0,1]:
    PR=RR=0
    F=100
    for line in open("trial%d_5.dat"%mode):
        i,j,k,c=map(int,line.split())
        c=abs(Q(c,10**17))
        M0=4**(i+j)*8**k
        PR+=c*M0
        angular=2*j*abs(2*j-1)
        if i==1: F+=c*4**j*(4+2*j*(2*j+5)+angular)
        RR+=c*M0*(64*(2*i*(2*i-1)+2*j*(2*j+5)+6+8*i*(2*i+1)+angular)+
                      k*(16*2**18+2*(i+j)*2**16+max(k-1,0)*2**21)+4*2**20)
    RR+=2**24
    print("mode",mode,"ceil |P| |R| |F|",*[s.ceiling(x) for x in (PR,RR,F)])
    if PR>=2**28 or RR>=2**57 or F>=2**20: raise ValueError("majorants")
print("PASS")
