"""Brinkmann gauge. Full u-dependent Einstein variation, Weyl contractions,
flat gauge determinant, co-rotating polarization matrix and exact Gaussian."""
import sympy as s
from itertools import product,combinations
from functools import lru_cache
u,v,x,y=s.symbols('u v x y',real=True)
A,B=[s.Function(z)(u) for z in ('A','B')]
H=A*(x*x-y*y)+2*B*x*y
t=[u,v,x,y]; D=range(4); transverse=(2,3)
g=s.Matrix([[H,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,1]])
ig=g.inv()
def deriv(i,h):return s.diff(h,t[i])
def box(F):return 2*s.diff(F,u,v)-H*s.diff(F,v,2)+s.diff(F,x,2)+s.diff(F,y,2)
def contract(i,j,k,w):return (deriv(j,w[i,k])+deriv(k,w[i,j])-deriv(i,w[j,k]))/2
inds=[(0,0),(0,2),(0,3),(2,2),(2,3),(3,3)]
h=s.zeros(4)
for i,j in inds:h[i,j]=h[j,i]=s.Function('h'+str(i)+str(j))(*t)
di=-ig*h*ig
@lru_cache(None)
def C(i,j,k,e=0):
    return s.expand(sum(ig[i,b]*contract(b,j,k,h if e else g)+(di[i,b]*contract(b,j,k,g) if e else 0) for b in D))
def curvature(a,b,c,d,e=0):
    return s.expand(deriv(c,C(a,d,b,e))-deriv(d,C(a,c,b,e))+sum(
        C(a,c,i,p)*C(i,d,b,e-p)-C(a,d,i,p)*C(i,c,b,e-p) for p in range(e+1) for i in D))
def check(M):assert all(s.expand(z)==0 for z in M)
check([sum(curvature(a,b,a,d) for a in D) for b,d in product(D,repeat=2)])
ric=s.Matrix(4,4,lambda i,j:sum(curvature(a,i,a,j,1) for a in D))
scalar=s.expand((ig*ric).trace())
tr=h[2,2]+h[3,3]
div={i:deriv(1,h[0,i])+sum(deriv(j,h[i,j]) for j in transverse) for i in transverse}
dd=deriv(1,deriv(1,h[0,0]))+sum(deriv(i,div[i]+deriv(1,h[0,i])) for i in transverse)
check([2*ric[1,1]+s.diff(tr,v,2),scalar-dd+box(tr)])
check([2*ric[1,i]-deriv(1,div[i]-deriv(i,tr)) for i in transverse])
check([2*ric[i,j]+box(h[i,j])+deriv(i,deriv(j,tr))-deriv(i,div[j])-deriv(j,div[i]) for i,j in product(transverse,repeat=2)])
print('vacuum, all six gauge-retained Einstein variations and scalar constraints verified')
pair=list(combinations(D,2))
def raised(metric):
    return s.Matrix(6,6,lambda i,j:metric[pair[i][0],pair[j][0]]*metric[pair[i][1],pair[j][1]]-metric[pair[i][0],pair[j][1]]*metric[pair[i][1],pair[j][0]])
M=raised(ig);vol=s.Matrix(6,6,lambda i,j:s.LeviCivita(*pair[i],*pair[j]))
R=s.Matrix(6,6,lambda i,j:sum(g[pair[i][0],a]*curvature(a,pair[i][1],*pair[j]) for a in D))
dR=s.Matrix(6,6,lambda i,j:sum(g[pair[i][0],a]*curvature(a,pair[i][1],*pair[j],1)+h[pair[i][0],a]*curvature(a,pair[i][1],*pair[j]) for a in D))
eps=s.Symbol('epsilon')
dM=raised(ig+eps*di).diff(eps).subs(eps,0)
W=R*M;Z=dR*M+R*dM;star=vol*M
check(W*W);check(W*star-star*W);check(star*star+s.eye(6))
dU=s.expand(8*(W*Z).trace())
dV=s.expand(8*(star*W*Z).trace())
p=(h[2,2]-h[3,3])/2;q=h[2,3]
check([dU-8*deriv(1,deriv(1,A*p+B*q))])
sign=1
check([dV-8*deriv(1,deriv(1,A*q-B*p))])
print('delta U=8 d_v^2(A h+ + B hx), delta V='+str(sign)+'*8 d_v^2(A hx - B h+)')
# Independent flat determinant by differentiation with respect to the six fields.
pu,k,px,py=s.symbols('pu k px py')
F=s.Matrix([pu,k,px,py]);eta=g.subs({A:0,B:0});rF=eta*F
w=(F.T*rF)[0]
rf=(w*h+F*F.T*tr-F*rF.T*h-h*rF*F.T)/2
eg=eta*rf*eta-eta*(eta*rf).trace()/2
M6=s.Matrix([eg[i,j] for i,j in inds]).jacobian([h[i,j] for i,j in inds])
det=s.factor(M6.det(method='domain-ge'))
ghost=s.factor((k*s.eye(4)+F*s.Matrix([[0,1,0,0]])).det())
check([det+k**8*w**2/32,ghost-2*k**4])
print('Einstein determinant',det,'gauge determinant',ghost)
# Heisenberg translations for the full coupled oscillator.
b=[s.Function(z)(u) for z in ('b1','b2')]
def act(f):
    return sum(a*s.diff(f,z)-a.diff(u)*z*f.diff(v) for a,z in zip(b,[x,y]))
Kb=s.Matrix([[A,B],[B,-A]])*s.Matrix(b)
comm=s.expand(box(act(q))-act(box(q)))
check([comm.subs({b[i].diff(u,2):Kb[i] for i in range(2)})])
print('Heisenberg commutator vanishes for b double prime = K b')
# Normalize V orientation to sign +. If needed, reverse the dual convention here.
a,d,c,X,z,Y,T=s.symbols('a d c X z Y T',real=True)
L=s.Matrix([[a,d/2],[d/2,c]])
O=s.Matrix([[A,B],[-B,A]])
I=s.I
check([(X*s.eye(2)+T*O.T*L*O).det()-X**2-X*T*(A**2+B**2)*(a+c)-T**2*(A**2+B**2)**2*(a*c-d**2/4)])
J=s.Matrix([[0,-1],[1,0]])
rot=X*s.eye(2)+2*I*z*J
check([(rot+Y*L).det()-(X**2-4*z**2+X*Y*(a+c)+Y**2*(a*c-d**2/4))])
# grad of two scalar invariants, after integration by parts; X acts directly
# on the two contractions in the rotating frame. Both helicities shifted.
for sgn in [-1,1]:
    eigen=s.Matrix([1,sgn*I])
    check(rot*eigen-(X+sgn*2*z)*eigen)
    check([(eigen.conjugate().T*L*eigen)[0]-a-c])
Drot=s.expand((rot+Y*X*L).det())
check([Drot-(X**2-4*z**2+X**2*Y*(a+c)+Y**2*X**2*(a*c-d**2/4))])
print('rotating GR and weight-eight, weight-ten determinants verified. weight-ten det',Drot)
E,mu,h0,alpha=s.symbols('E mu h0 alpha')
phase=I*k*v-I*E*u-h0*k*(y**2+I*x**2)/2
gauss=s.exp(phase)
check([s.simplify(box(gauss).subs({A:h0**2,B:0})/gauss)-k*(2*E-h0*(1+I))])
R=s.Matrix([[s.cos(alpha*u),-s.sin(alpha*u)],[s.sin(alpha*u),s.cos(alpha*u)]])
check((R.diff(u)-alpha*R*J).applyfunc(s.trigsimp))
hf=s.Matrix([p,q])
check((R.T*(R*hf).applyfunc(box)-hf.applyfunc(box)-2*alpha*J*hf.diff(v)).applyfunc(s.trigsimp))
print('exact Gaussian residual and co-rotating derivative term verified')
