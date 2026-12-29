if not __debug__: raise SystemExit("Unoptimized Python required")
"""Transverse-frame derivation and Koszul connection."""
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
metricBL=g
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
def zero(x):
    v=simp(x)
    if v!=0: raise ValueError(f(v))
# Real conjugate entries are included. These six columns encode the full
# connection, hence all 12 complex spin coefficients without sign ambiguity.
P=r+I*a*u; Q=r-I*a*u; c=S.sqrt(B/2)
table=V([[0,0,0,-I*a*c/P**2,I*a*c/Q**2,0],
 [r*D/R**2-D.diff(r)/(2*R),I*a*c/R,-I*a*c/R,0,0,-I*a*u*D/R**2],
 [I*a*c/P**2,0,1/P,0,-D/(2*R*Q),-c*(B.diff(u)/(2*B)-I*a/P)/P],
 [-I*a*c/Q**2,1/Q,0,-D/(2*R*P),0,c*(B.diff(u)/(2*B)+I*a/Q)/Q]])
from itertools import combinations
for i in range(4):
    for col,(j,k) in enumerate(combinations(range(4),2)): zero(nab(i,j,k)-table[i,col])
# NP coefficient convention in the order (l,n,m,mbar) of the derivative.
spin={}
for i,(k1,k2,k3) in enumerate(zip(
        ('kappa','tau','sigma','rho'),('pi','nu','mu','lambda'),
        ('epsilon','gamma','beta','alpha'))):
    spin[k1]=-nab(i,0,2)
    spin[k2]=nab(i,1,3)
    spin[k3]=(nab(i,2,3)-nab(i,0,1))/2
    zero(spin[k1]+table[i,1])
    zero(spin[k2]-table[i,4])
    zero(spin[k3]-(table[i,5]-table[i,0])/2)
for name in ['kappa','sigma','lambda','nu','epsilon']:zero(spin[name])
print('All 12 NP coefficients agree:',', '.join(spin))
def directional(i,fn):
    return basis[i][1]*fn.diff(r)+basis[i][2]*fn.diff(u)
def physical(fn):
    return simp(fn.subs({D:D0,B:B0}).doit())
@lru_cache(None)
def curvature(i,j,k,t):
    v=directional(i,nab(j,k,t))-directional(j,nab(i,k,t))
    for p in range(4):
        b=p^1
        v+=metric[p,b]*(nab(j,k,p)*nab(i,b,t)-nab(i,k,p)*nab(j,b,t)-bracket(i,j,p)*nab(b,k,t))
    return physical(simp(v))
psi=-M/Q**3
zero(curvature(0,2,3,1)+psi+h)
for args in [(0,2,0,2),(0,1,0,2),(0,1,3,1),(1,3,1,3)]:zero(curvature(*args))
for j in range(4):
    for k in range(j,4):zero(sum(metric[i,i^1]*curvature(i,j,k,i^1) for i in range(4))-3*h*metric[j,k])
print('Ric=3h g, Weyl=(0,0,-M/(r-iau)^3,0,0)')
# Solve the Weyl symmetries in a perturbed transverse frame.
import sympy as s
import itertools as it
from functools import cache
eta=[-1,-1,1,1]
pairs=list(it.combinations(range(4),2))
def base():
 a=s.symbols('c:21');b=dict(zip(it.combinations_with_replacement(range(6),2),a))
 @cache
 def c(i,j,k,l):
    if i==j or k==l:return 0
    if i>j:return -c(j,i,k,l)
    if k>l:return -c(i,j,l,k)
    return b[tuple(sorted([pairs.index((i,j)),pairs.index((k,l))]))]
 w=s.symbols('w:6')
 eq=[sum(eta[i]*c(i,j,i^1,l) for i in range(4)) for j,l in it.combinations_with_replacement(range(4),2)]+[c(0,1,2,3)+c(0,2,3,1)+c(0,3,1,2)]
 eq+= [c(*v)-y for v,y in zip([(0,2,0,2),(0,3,0,3),(0,2,3,1),(0,3,2,1),(1,3,1,3),(1,2,1,2)],w)]
 eq+= [c(0,1,i,j) for i in range(2) for j in [2,3]]
 sol=s.solve(eq,a)
 return w,s.MutableDenseNDimArray([s.sympify(c(*v)).subs(sol) for v in it.product(range(4),repeat=4)],(4,)*4)
w,C=base()
# Infinitesimal Lorentz rotations. The tangent map on the two complex
# longitudinal scalars is invertible when Psi2 is nonzero.
angles=S.symbols('theta:6')
skew=V.zeros(4)
for (i,j),angle in zip(pairs,angles):
    skew[i,j]=angle
    skew[j,i]=-angle
gen=skew*metric
def rotate(indices):
    e=0
    for i,k in enumerate(indices):
        for j in range(4):
            e+=gen[k,j]*C[tuple(indices[:i]+[j]+indices[i+1:])]
    return S.expand(e.subs(dict.fromkeys([w[0],w[1],w[4],w[5]],0)))
for i,j in [(0,2),(0,3),(1,3),(1,2)]: zero(rotate([i,j,i,j]))
longitudinal=V([rotate([0,1,i,j]) for i in [0,1] for j in [2,3]])
jac=longitudinal.jacobian(angles[1:5])
zero(jac.det()**2-81**2*w[2]**4*w[3]**4)
print('Lorentz orbit and transverse gauge Jacobian OK')
# Ingoing coordinates and the regular boost (D l,n/D).
ingoing=V.eye(4)
ingoing[0,1]=A/D
ingoing[3,1]=a*X/D
regular=(ingoing*dual*S.diag(D,1/D,1,1)).applyfunc(simp)
if any(v.has(D**-1) for v in regular):raise ValueError(regular)
zero(regular.det()**2-dual.det()**2)
zero(D**2/D-D)
zero(D/(4*Q**4)/D**2-1/(4*Q**4*D))
print('Ingoing boost and extreme curvature weights OK')
def g(i,j,k):
 if j==k:return 0
 if j>k:return -g(i,k,j)
 return s.Symbol('g%d%d%d'%(i,j,k))
def div(j,k,l):
 out=0
 for i in range(4):
    a=[i,j,k,l]
    out+=eta[i]*sum(s.Symbol('d%dw%d'%(i^1,h))*C[tuple(a)].coeff(y) for h,y in enumerate(weyl))
    for p,b in enumerate(a):
     for t in range(4):out-=eta[i]*eta[t]*g(i^1,b,t)*C[tuple(a[:p]+[t^1]+a[p+1:])]
 return s.expand(out)
def cur(i,j,k,l):
 o=0
 for p in range(4):
    o+=eta[p]*(g(j,k,p)*g(i,p^1,l)-g(i,k,p)*g(j,p^1,l)-(g(i,j,p)-g(j,i,p))*g(p^1,k,l))
 return s.expand(o)
weyl=w
w=S.Symbol('w',real=True)
K=A*w-a*X*m; U=a*w*(1-u*u)-X*m
def pot(Y,T,z,spin):
    return -(T+spin*Y.diff(z)/2)**2/Y+2*spin*T.diff(z)+3*Y.diff(z,2)/2
def project(e):
    sub={g(i,j,k):table[i,col] for i in range(4) for col,(j,k) in enumerate(pairs)}
    return simp(e.xreplace(sub))
def bianchi(row,conn,idx,der):
    e=div(*row)
    zero(e.coeff(conn)+3*weyl[2])
    c=e.coeff(weyl[idx])
    zero(e+S.Symbol('d%dw%d'%(der,idx))+3*conn*weyl[2]-c*weyl[idx])
    return -project(c)
def decouple(i,j,idx,spin):
    # d_i sigma - d_j kappa + A1 sigma + A2 kappa = -delta Psi
    sig,kap=g(j,i,j),g(i,i,j)
    aa=cur(i,j,i,j)
    e1,e2=aa.coeff(sig),aa.coeff(kap)
    zero(aa-e1*sig-e2*kap)
    c1=bianchi((j,i,j),sig,idx,i^1)
    c2=bianchi((i,i,j),kap,idx,j^1)
    # sigma, kappa = -(inner directional derivative + c) Psi / (3 Psi2).
    # Bake the balanced field normalisation into both product-rule factors.
    normal=1/D if spin==2 else D/(4*Q**4)
    def shift(k,fac):
        return simp((-I*w*basis[k][0]+I*m*basis[k][3])+directional(k,fac)/fac)
    def product(k,v,c):
        u0=simp(shift(k,normal/psi)+v)
        v0=simp(shift(k^1,normal)+c)
        a1,a2=basis[k][1:3]; b1,b2=basis[k^1][1:3]
        return V([a1*b1,a1*b2+a2*b1,a2*b2,
            directional(k,b1)+u0*b1+a1*v0,directional(k,b2)+u0*b2+a2*v0,
            directional(k,v0)+u0*v0])
    op=-2*R*(product(i,project(e1),c1)-product(j,-project(e2),c2)-V([0,0,0,0,0,3*psi]))
    target=V([D,0,B,D.diff(r),B.diff(u),pot(D,I*K,r,spin)+pot(B,U,u,spin)])
    for n,v in enumerate(op-target):
        d=simp(v)
        if d!=0:zero(physical(d))
    print('Transverse Bianchi + Ricci -> balanced second-order coefficients, spin',spin)
for args in [(0,2,0,2),(1,3,4,-2)]:decouple(*args)
z=S.Symbol('z')
Y=1+(1+a*a)*z*z-2*M*z**3+a*a*z**4
T=-I*(w-a*(m*(1-a*a)-a*w)*z*z)
for spin in [-2,2]:
    zero((pot(D0,I*K,r,spin)+2*D0/r**2-D0.diff(r)/r).subs({h:-1,r:1/z})-pot(Y,T,z,spin))
    zero((4*z**3*D0-z**2*D0.diff(r)).subs({h:-1,r:1/z})-Y.diff(z))
    zero((z**4*D0).subs({h:-1,r:1/z})-Y)
    zero(pot(B0,U,u,spin).subs(u,-u)-pot(B0,U,u,-spin))
print('Balanced inversion and spin reflection OK')
# Carter frame conversion in the compactification ghat=z^2 g.
# delta C_{physical frame}=z^2 delta Chat_{unphysical frame}.
for scale,boost,phase,goal in [
 (D,2*R/D,R/P**2,2*(1-I*a*u*z)**2),
 (4*Q**4/D,D/(2*R),R/Q**2,2*(1-I*a*u*z)**2)]:
    zero((scale*boost*phase).subs(r,1/z)*z**2-goal)
# In the (t,z,u,phi) chart, remove the spin phase and divide the physical
# Carter vectors by z. Their compact components have zero linear coefficient.
Sigma0=1+a*a*u*u*z*z
for sign in [-1,1]:
    compact=V([1+a*a*z*z,-sign*Y,0,a*(1-a*a)*z*z])/S.sqrt(2*Sigma0*Y)
    for entry in compact:zero(entry.diff(z).subs(z,0))
for entry in V([I*a*(1-u*u),0,-B,I*X])/S.sqrt(2*B*Sigma0):
    zero(entry.diff(z).subs(z,0))
# After conjugating the second Weyl component the phase also conjugates.
ev,odd=S.symbols('even odd')
plus=(1-I*a*u*z)**2*(ev+odd*z)
minus=(1+I*a*u*z)**2*(ev-odd*z)
zero((plus-minus).subs(z,0))
zero(diff(plus+minus,z).subs(z,0))
zero(diff(S.sqrt(1+a*a*z*z),z).subs(z,0))
# Boyer-Lindquist defining function is geodesic to the needed order.
zero(diff((z**4*D0.subs({r:1/z,h:-1})/(1+a*a*u*u*z*z)).cancel(),z).subs(z,0))
for i in [0,2,3]:
    for j in [0,2,3]:
        zero(diff(simp(z*z*metricBL[i,j].subs({D:D0,B:B0}).subs({r:1/z,h:-1})),z).subs(z,0))
