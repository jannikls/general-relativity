"""Carter frame, no speciality assumptions or black-hole tensor tables."""
import sympy as sp
from itertools import product, combinations
import json
from common import finish, check
r,z,m,q,A,p=sp.symbols('r z m q A p') # A=a^2, p=1/L^2
D=r*r+z*z
R=(r*r+A)*(1+p*r*r)-2*m*r+q*q
Z=(A-z*z)*(1-p*z*z)
g=[D/R,D/Z,-R/D,Z/D]
I=range(4)
pairs=list(combinations(I,2))
def red(x):
    return sp.factor(sp.cancel(x)) if x!=0 else sp.S.Zero
def deriv(i,x):
    return sp.diff(x,(r,z)[i]) if i<2 else sp.S.Zero
# theta^2=d tau+z^2 d psi, theta^3=d tau-r^2 d psi
f=sp.MutableDenseNDimArray.zeros(4,4,4)
for i,j,h,v in [(0,2,3,2*r),(0,3,3,-2*r),(1,2,2,-2*z),(1,3,2,2*z)]:
    f[i,j,h]=v/D
    f[j,i,h]=-v/D
# Koszul, nabla_i E_j = B[i,j,k] E_k
B=sp.MutableDenseNDimArray.zeros(4,4,4)
for i,j,k in product(I,repeat=3):
    B[i,j,k]=red(((deriv(i,g[j]) if j==k else 0)+(deriv(j,g[k]) if i==k else 0)
                  -(deriv(k,g[i]) if i==j else 0)+f[i,j,k]*g[k]
                  -f[j,k,i]*g[i]+f[k,i,j]*g[j])/(2*g[k]))
    if j<i: check('torsion', B[i,j,k]-B[j,i,k]-f[i,j,k])
def curv(i,j,k,l):
    return red(g[k]*(deriv(i,B[j,l,k])-deriv(j,B[i,l,k])
        +sum(B[j,l,h]*B[i,h,k]-B[i,l,h]*B[j,h,k]-f[i,j,h]*B[h,l,k] for h in I)))
C={}
for i,j in pairs:
    for k,l in pairs:
        C[i,j,k,l]=curv(i,j,k,l)
        if (k,l)<(i,j): check('pair',C[i,j,k,l]-C[k,l,i,j])
def cur(i,j,k,l):
    if i==j or k==l: return sp.S.Zero
    return (1 if (i<j)==(k<l) else -1)*C[min(i,j),max(i,j),min(k,l),max(k,l)]
check('Bianchi',cur(0,1,2,3)+cur(0,2,3,1)+cur(0,3,1,2))
pot=[0,0,-q*r/D,0]
F=sp.Matrix(4,4,lambda i,j:red(deriv(i,pot[j])-deriv(j,pot[i])-sum(f[i,j,k]*pot[k] for k in I)))
F2=red(sum(2*F[i,j]**2/(g[i]*g[j]) for i,j in pairs))
for j in I:
    check('Maxwell',sum((deriv(i,F[i,j])-sum(B[i,i,k]*F[k,j]+B[i,j,k]*F[i,k] for k in I))/g[i] for i in I))
ric=sp.Matrix(4,4,lambda i,j:red(sum(cur(k,i,k,j)/g[k] for k in I)))
for i,j in product(I,repeat=2):
    check('Einstein',ric[i,j]-2*sum(F[i,k]*F[j,k]/g[k] for k in I)
          +((3*p+F2/2)*g[i] if i==j else 0))
scal=red(sum(ric[i,i]/g[i] for i in I))
ric2=red(sum((ric[i,j]**2/(g[i]*g[j])).cancel() for i,j in product(I,repeat=2)))
riem=red(sum(red(4*C[i,j,k,l]**2/(g[i]*g[j]*g[k]*g[l])) for (i,j),(k,l) in product(pairs,repeat=2)))
weyl=red(riem-2*ric2+scal**2/3)
euler=red(riem-4*ric2+scal**2)
def even(n):
    return sum((-1)**(j//2)*sp.binomial(n,j)*r**(n-j)*z**j for j in range(0,n+1,2))
w=48*(m*m*even(6)-2*m*q*q*even(5)+q**4*even(4))/D**6
for name,val in [('R',scal+12*p),('R2',scal**2-144*p*p),('F2',F2+2*q*q*even(4)/D**4),
                 ('traceless',ric2-scal**2/4-4*q**4/D**4),('C2',weyl-w),('E4',euler-w+8*q**4/D**4-24*p*p),
                 ('Kerr',weyl.subs(q,0)-48*m*m*even(6)/D**6),
                 ('volume',sp.prod(g)+1)]:
    check(name,val)
# Induced curvature at a large-r timelike cutoff from Gauss.
K=sp.Matrix(3,3,lambda i,j:B[i+1,0,j+1])
Rh=red(scal-2*ric[0,0]/g[0]+(K.trace()**2-(K*K).trace())/g[0])
t=sp.Symbol('t',positive=True)
# sqrt(-h) = sqrt(D R), with z=a cos(theta) and the separate constant Jacobian.
U=sp.series((D*R*t**6/p).subs(r,1/t),t,0,4).removeO()-1
bound=sp.series(((1+U/2)*(1-Rh.subs(r,1/t)/(4*p))).expand(),t,0,4).removeO()
check('counterterm',bound-1-3*z**2*t**2+m*t**3/p)
finish('geometry',{'R':str(scal),'F2':str(F2),'Riemann2':str(riem),'Ricci2':str(ric2),
 'C2':str(weyl),'E4':str(euler),'boundary_R':str(Rh),'boundary_rescaled':str(sp.factor(bound)),
 'method':'Koszul and curvature in unnormalised Carter frame over QQ(r,z,m,q,A,p)'})
