"""Cross-check the on-shell polar substitution in orbit coordinates at a general point.
Only our odd_tensor coordinate differentiator and SymPy are used."""
from sympy import symbols,Matrix,Rational,expand,cancel,factor
import odd_tensor as o
from odd_tensor import t,z,u,r,J,jet,ok,ric
q=Rational(1,3)
g=1+q
D,U,W,nu,mu,nd,np,mp=symbols('D U W nu mu nd np mp')
mass=(1/r**2+U**2-W**2)/2
G=2*mass-g*D/2
H=1-G*z*z
R=jet(r,r*U,r*W,-r*(mass+q*D/2),0,r*(mass-D/2))
# Fluid rapidity relative to conformal coordinates with vanishing first connection.
b=jet(0,nu,mu,nd-nu*mu,np-mu**2+G,mp-mu*nu)
def field(name):
    v,a,c,d,e,f=symbols(name+' '+name+'t '+name+'p '+name+'tt '+name+'pt '+name+'pp')
    return v,a,c,d,e,f,jet(v,a,c,d-nu*c,e-mu*c,f-mu*a)
K,Kt,Kp,Ktt,Kpt,Kpp,k=field('K')
C,Ct,Cp,Ctt,Cpt,Cpp,c=field('C')
P,Pt,Pp,Ptt,Ppt,Ppp,p=field('P')
eta,A,B,O=symbols('eta A B O')
# Use local Legendre data (value, first derivative)=(1,1) at the equator.
# Scalar, gradient and trace-free parts are compared in separate tensor components.
Y=1+u-J*u*u/2
L=(1-u*u/2)**2
o.g=Matrix.diag(-H,H,R**2,R**2*L)
o.h=Matrix.diag(*[H*Y*((c+k)*(1+2*b**2)+2*p*b)]*2,R**2*k*Y,R**2*k*Y*L)
o.h[0,1]=o.h[1,0]=-H*Y*(2*b*(c+k)+(1+2*b**2)*p)
o.h[0,0]-=2*eta*H*Y*(1+b*b)
o.h[0,1]+=2*eta*H*Y*b
o.h[1,0]=o.h[0,1]
o.h[1,1]-=2*eta*H*Y*b*b
o.metric.cache_clear();o.inv=o.metric(0,()).inv()
o.inverse.cache_clear();o.ga.cache_clear()
for i,w in enumerate((D,q*D,q*D*r*r,q*D*r*r)):ok(ric(i,i)-w)
ok(ric(0,1))
ok(ric(2,2,1)-ric(3,3,1)-eta*J)
print('PASS background and angular trace-free polar equations')
V=[1,1,r,r]
T=[D,q*D,q*D,q*D]
sg=[-1,1,1,1]
def frame(a,b):return expand(ric(a,b,1).subs(eta,0)/(V[a]*V[b]))
trace=sum(sg[i]*frame(i,i)-T[i]*[K+C,K+C,K,K][i] for i in range(4))
F=C+K
# Velocity variation in covariant orthonormal slots.
du=[F/2,B-P/2,A/r,0]
def eq(i,j):
    h=o.metric(1,())[i,j].subs(eta,0)/(V[i]*V[j])
    stress=D*(q*h-g*(du[i]*int(j==0)+du[j]*int(i==0)))+T[i]*O*int(i==j)
    return expand(frame(i,j)-sg[i]*trace*int(i==j)/2-stress)
res=Matrix([eq(i,j) for i,j in [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]])
keys=[Pt,Ctt,Ktt,B,O,A]
mat=res.jacobian(keys)
ok(mat.det()+D**3*g*g/(4*r*r))
assert mat[4,0]==1/(2*r)
ok(res[4]*2*r-Pt-2*nu*F-2*mu*P-Cp)
print('PASS independent six-row determinant and radial-angular equation')
# Differentiate only the now known equation for dot psi.
res=res.subs(Ppt,-2*np*F-2*nu*(Kp+Cp)-2*mp*P-2*mu*Pp-Cpp)
result=mat.inv()*(-res.subs(dict.fromkeys(keys,0)))
pt,ctt,ktt,bf,of,af=list(map(cancel,result))
ok(pt+2*nu*F+2*mu*P+Cp)
ok(2*D*g*af-Pp-2*mu*F-2*nu*P-Ct-2*Kt)
ok(D*g*bf-Kpt+W*Ct-U*Cp+(mu-2*U)*Kp-
   ((J+2)/r**2+2*U*(2*mu+U)-2*W*(2*nu+W)+D*(q-1))*P/2)
ok(D*of+Kpp-2*U*Pp-(J/r**2+2*U*(2*mu+U)-D)*F+(J-2)*C/(2*r**2)
   -2*(nu*U+(mu+U)*W)*P-U*Ct-(mu+2*U)*Kt-W*Cp+2*W*Kp)
ok(ctt-Cpp-2*(mu-U)*Pp-2*(2*nu**2+D-6*mass-2*U*(mu-U))*F+(J-2)*C/r**2+
   3*mu*Ct+4*(mu-U)*Kt-(5*nu-2*W)*Cp-2*(2*mu*nu-2*(mu-U)*W+mp-nd)*P)
ok(ktt-q*Kpp+2*q*U*Pp+g*U*Ct+(4*U+q*(mu+2*U))*Kt-W*(1-q)*Cp-(nu+2*W*q)*Kp-
   (2*(1/r**2-W**2+q*D/2)-q*(J/r**2+2*U*(2*mu+U)-D))*F-(J-2)*g*C/(2*r**2)+
   2*(-mu*W*(1-q)+(nu+W)*U*g)*P)
print('PASS recovered three metric evolution and three matter rows in conformal coordinates')
