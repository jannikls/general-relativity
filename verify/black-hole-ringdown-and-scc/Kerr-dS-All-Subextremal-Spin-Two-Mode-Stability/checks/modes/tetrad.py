if not __debug__: raise RuntimeError("no optimization")
import sympy as S
from sympy import I,Matrix as V,diff,factor as f
r,u,a,h,M,s,m,w,L=S.symbols('r u a h M s m w L',real=True)
A=r*r+a*a; al=h*a*a; X=1+al; G=1+al*u*u
D=A*(1-h*r*r)-2*M*r; B=(1-u*u)*G
R=r*r+a*a*u*u
D0,B0=D,B
D,B=S.Function("Delta")(r),S.Function("B")(u)
l=V([A/D,1,0,a*X/D]); n=V([A,-D,0,a*X])/(2*R)
p=V([I*a*(1-u*u),0,-B,I*X])/(S.sqrt(2*B)*(r+I*a*u))
q=p.xreplace({I:-I})
basis=[l,n,p,q]
dual=V.hstack(*basis)
metric=V([[0,-1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,1,0]])
def simp(x):return S.cancel(S.together(x))
# covectors of the tetrad in the metric
dt=V([1,0,0,-a*(1-u*u)/X]);df=V([a,0,0,-A/X])
g=(-D*dt*dt.T+B*df*df.T)/R+S.diag(0,R/D,R/B,0)
cov=(g*dual).applyfunc(simp)
print("metric assembled")
assert (dual.T*cov-metric).applyfunc(simp).is_zero_matrix
assert simp(g[:4:3,:4:3].det()*R**2/(D*B)+R**2/X**2)==0
from functools import lru_cache
@lru_cache(None)
def bracket(i,j,k):
    if i>=j:return -bracket(j,i,k) if i>j else 0
    x,y=basis[i],basis[j]
    return simp(cov[:,k].dot(sum((x[t]*y.diff(z)-y[t]*x.diff(z) for t,z in [(1,r),(2,u)]),V.zeros(4,1))))
@lru_cache(None)
def nab(i,j,k):
    return simp((bracket(i,j,k)-bracket(j,k,i)+bracket(k,i,j))/2)
rho=-nab(3,0,2); tau=-nab(1,0,2)
conn=V([(nab(i,0,1)-nab(i,2,3))/2 for i in range(4)])
print("brackets")
F=4*R*(dual*metric*conn+rho*n-tau*q)
target=V([A*D.diff(r)/D-4*r-I*a*(4*u+(1-u*u)*B.diff(u)/B),D.diff(r),0,a*X*D.diff(r)/D-I*X*B.diff(u)/B])
for i in range(4):
    v=simp(F[i]-target[i])
    print(i,v)
    assert v==0
print('tetrad connection OK')
target=target.subs({D:D0,B:B0}).doit()
g=g.subs({D:D0,B:B0})
D,B=D0,B0
psi=-M/(r-I*a*u)**3
norm=(target.T*g*target)[0]/(4*R)
assert simp(norm+4*R*psi+4*h*r*r+X**2*u*u/B)==0
print('curvature term OK')
def directional(i,f):
    return basis[i][1]*f.diff(r)+basis[i][2]*f.diff(u)
def curvature(i,j,k,t):
    v=directional(i,nab(j,k,t))-directional(j,nab(i,k,t))
    for p in range(4):
        b=p^1
        v+=metric[p,b]*(nab(j,k,p)*nab(i,b,t)-nab(i,k,p)*nab(j,b,t)-bracket(i,j,p)*nab(b,k,t))
    return simp(simp(v).subs({S.Function("Delta")(r):D,S.Function("B")(u):B}).doit())
assert simp(curvature(0,2,3,1)+psi+h)==0
for i,j,k,t in [(0,2,0,2),(0,1,0,2),(0,1,3,1),(1,3,1,3)]:
    assert curvature(i,j,k,t)==0
for j in range(4):
    for k in range(j,4):
        assert simp(sum(metric[i,i^1]*curvature(i,j,k,i^1) for i in range(4))-3*h*metric[j,k])==0
print("Einstein, type D, Psi2 OK")
K=A*w-a*X*m; U=a*w*(1-u*u)-X*m
xi=V([-I*w,0,0,I*m])
dual=dual.subs({S.Function("Delta")(r):D,S.Function("B")(u):B})
assert simp((xi.T*dual*metric*dual.T*xi)[0]*R-K**2/D+U**2/B)==0
def pot(Y,T,z):
    return -(T+s*Y.diff(z)/2)**2/Y+2*s*T.diff(z)+(2*s*s+1)*Y.diff(z,2)/6
# f = D^(s/2) R
change=s*D.diff(r,2)/2+s*s*D.diff(r)**2/(4*D)
zeroth=K**2/D-U**2/B+s*target.dot(xi)+s*D.diff(r,2)/2+s*s*(norm+4*R*psi)-2*h*R
assert simp(zeroth-change-pot(D,I*K,r)-pot(B,U,u))==0
print("wave operator and both separated potentials OK")
