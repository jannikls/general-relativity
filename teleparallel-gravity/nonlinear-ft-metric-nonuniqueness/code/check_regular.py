"""Exact spherical calculation by compact coframe variation in a moving basis.
Standalone SymPy. Neither the Einstein equation nor a spherical Lagrangian is used.
"""
from itertools import product
import sympy as s
I=range(4)
triples=list(product(I,repeat=3))
sigma=(-1,1,1,1)
r,J,c,b,t,Y,v,dt,dY=s.symbols('r J c b t Y v dt dY')
kap=(J*J-c*c)/(2*r)
m=kap-c
K=2*m+c
f=1+c/r
j=J/r
a=c/J
D=f*f-j*j
def check(e):
    val=s.cancel(e)
    if val!=0: raise AssertionError(s.factor(val))
# Generic action model. Derive transport identities from the defining profiles.
p,A,H,F,P,Q=s.symbols('p a0 phi f phi_p phi_pp')
def dp(u):
    return u.diff(p)+P*u.diff(H)-H*u.diff(F)+Q*u.diff(P)
U=-p*H-F
M=A*A/H**2
d=(p-U/H)/12
mass=M-U*r**3/(12*H)
orient=-d*r**3
W=orient+mass
square=orient**2+2*r*W
y=dp(orient)+orient*P/H
check(dp(U)+p*P)
check(dp(mass)+(2*mass+orient)*P/H)
check(y+r**3*(1+2*p*P/H)/12)
check(dp(square)-2*(r+orient)*y+2*square*P/H)
check(mass.diff(r)+r*r*U/(4*H))
check(orient.diff(r)-r*r*(-p+U/H)/4)
check(dp(U/(4*H))-(-p/4-U/(4*H))*P/H)
print("PASS generic profile derivatives")
# d/dot = (1/B) d/ds. Work modulo J²=c²+2r(m+c) by eliminating m.
Br=-r*c*Y/J**3  # logarithmic radial derivative from differentiating the quadrature
cr=r*r*(t+b)
jr=(kap+r*r*r*t+c*cr)/J
jt=(r+c)*Y/J-J*v
variables=[r,J,c,b,t,Y]
def chain(e,values):
    return sum(s.diff(e,k)*u for k,u in zip(variables,values))
def dot(e):
    return chain(e,[0,jt,Y-c*v,(t-b)*v,dt,dY])
def dr(e):
    return chain(e,[1,jr,cr,0,0,r*r*(dt+2*t*v)-Y*Br])
check(dot(m)+K*v)
check(dr(m)+r*r*b)
check(f-j*a-1)
check(D-1+2*m/r)
check(Br+dot(K/(D*J))+v*(J**2+K**2)/(r*D**2*J))
# de^0,de^i by exterior differentiation, axes aligned with n only at the event.
T0=s.cancel(dr(f)+f*Br-dot(a))
T1=s.cancel(dr(j)+j*Br)
S={k:s.S.Zero for k in triples}
def add(i,k,l,val): S[i,k,l],S[i,l,k]=val,-val
add(0,1,0,T0)
add(1,1,0,T1)
for k in (2,3):
    add(k,0,k,-j/r)
    add(k,1,k,j*a/r)
# Treat all 64 entries as independent first, then antisymmetrize.
u=dict(zip(triples,s.symbols('u0:64')))
V=lambda x,c:sum(x[a,a,c] for a in I)
T=sum(sigma[jj]*u[i,jj,k]*(sigma[i]*sigma[k]*u[i,jj,k]+2*u[k,jj,i])/4
      for i,jj,k in triples)-sum(sigma[k]*V(u,k)**2 for k in I)
ev={u[k]:S[k] for k in triples}
check(T.xreplace(ev)-4*t)
Pi={(i,k,l):s.cancel((T.diff(u[i,k,l])-T.diff(u[i,l,k])).xreplace(ev)) for i,k,l in triples}
def angular(h,l):
    # Apply d n(E_A) = e_A/r to every internal axis, including the output axis.
    def rot(A,i,k): return int(i==A and k==1)-int(i==1 and k==A)
    return sum(rot(A,h,k)*Pi[k,A,l]+rot(A,A,k)*Pi[h,k,l]+rot(A,l,k)*Pi[h,A,k]
               for A in (2,3) for k in I)/r
changed=[]
for h,l in product(I,repeat=2):
    # delta e^h = X^h_l e^l, independently variable. Divide rows by phi.
    alg=4*(t-b)*int(h==l)+sum(Pi[h,i,k]*S[l,i,k]/2 for i,k in product(I,repeat=2))
    alg-=sum(Pi[i,l,k]*S[i,h,k] for i,k in product(I,repeat=2))
    div=dot(Pi[h,0,l])-j*dr(Pi[h,0,l])-a*dot(Pi[h,1,l])+f*dr(Pi[h,1,l])
    div+=angular(h,l)+v*(Pi[h,0,l]-a*Pi[h,1,l])
    div-=sum(V(S,k)*Pi[h,k,l] for k in I)
    check(alg-div)
    if s.cancel(angular(h,l))!=0: changed.append((h,l))
if not changed: raise AssertionError("blind angular control")
print("PASS T=4t, shift derivative and all 16 regular action rows. Dropping angular derivatives changes",changed)
# Verify the square independently via the base Cartan connection and warped Hessian.
# w=T0 e0 - T1 e1. d(w)=sectional curvature times e0 wedge e1.
w0=s.cancel(T0*f-T1*j)
w1=s.cancel(T0*a-T1)
section=s.cancel(dot(w1)-dr(w0)-w0*Br)
E=[lambda x:dot(x)-j*dr(x),lambda x:-a*dot(x)+f*dr(x)]
grad=[-j,f]
Hess=s.Matrix(2,2,lambda i,k:s.cancel(E[i](grad[k])-[T0,-T1][i]*grad[1-k]))
check(Hess[0,1]-Hess[1,0])
base=s.diag(-1,1)
Ric2=section*base-2*Hess/r
Rang=(1-D-r*s.trace(base*Hess))/r**2
value=s.trace((base*Ric2)**2)+2*Rang**2
z=-2*kap/r-2*r**2*t
check(4*value-(4*b)**2-(4*b-4*v*(J*J-c*c)/(J*r*r))**2-2*(4*b+v*z/J)**2)
print("PASS warped Ricci square")

# Principal derivative of T on the switched PG jet. The same chain rule branch
# must vanish for every Lorentz direction with k=e^0, but not for spatial k.
speed=s.symbols('speed',positive=True)
pg={k:s.S.Zero for k in triples}
for i,eig in [(1,-speed/(2*r)),(2,speed/r),(3,speed/r)]:
    pg[i,0,i]=eig
    pg[i,i,0]=-eig
bg={u[k]:pg[k] for k in triples}
check(T.xreplace(bg))
alpha=s.symbols('X0:6')
X=s.zeros(4)
for ix,(a,b) in enumerate([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]):
    X[a,b]=alpha[ix]
    X[b,a]=-sigma[a]*sigma[b]*alpha[ix]
def symbol(k):
    return sum(T.diff(u[a,b,c]).xreplace(bg)*(int(k==b)*X[a,c]-int(k==c)*X[a,b])
               for a,b,c in triples)
check(symbol(0))
check(symbol(1)+4*alpha[0]*speed/r)
print("PASS front symbol: all 6 Lorentz directions for the time normal, nonzero radial control")
