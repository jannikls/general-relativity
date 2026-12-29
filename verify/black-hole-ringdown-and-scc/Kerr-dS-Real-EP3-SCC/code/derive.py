"""Exact separation and Frobenius checks."""
if not __debug__: raise RuntimeError("no optimization")
import sympy as s
r,u,a,M,h,Q,m,w,L,b=s.symbols('r u a M h Q m w L b')
D0=(r*r+a*a)*(1-h*r*r)-2*M*r+Q**2
B0=(1-u*u)*(1+h*a*a*u*u)
X=s.symbols("X")
D,B=s.Function("D")(r),s.Function("B")(u)
rho=r*r+a*a*u*u
def square(v):
    v=s.Matrix(v)
    return v*v.T
# BL coordinates t,phi,r,cos(theta)
A=(-D*square([1,-a*(1-u*u)/X])+B*square([a,-(r*r+a*a)/X]))/rho
assert s.cancel(A.det()+D*B/X**2)==0
g=s.diag(A,rho/D,rho/B)
gi=s.diag(-X**2*A.adjugate()/(D*B),D/rho,B/rho)
assert all(s.cancel(v)==0 for v in g*gi-s.eye(4))
R=s.Function("R")(r)
S=s.Function("S")(u)
der=[lambda f:-s.I*w*f,lambda f:s.I*m*f,lambda f:f.diff(r),lambda f:f.diff(u)]
kg=X*sum(der[i](rho/X*gi[i,j]*der[j](R*S)) for i in range(4) for j in range(4))-rho*h*b*R*S
K=(r*r+a*a)*w-a*m*X
J=a*w*(1-u*u)-m*X
rad=(D*R.diff(r)).diff(r)+(K**2/D-L-b*h*r*r)*R
ang=(B*S.diff(u)).diff(u)+(L-J**2/B-b*h*a*a*u*u)*S
assert s.cancel(kg-S*rad-R*ang)==0
print("sqrt(-g) =",rho/X," radial and angular divergence equations verified")
subs={D:D0,B:B0,X:1+h*a*a}
print(rad.subs(subs).doit(),ang.subs(subs).doit())
A=A.subs(subs)
D,B,X,K,J=D0,B0,subs[X],K.subs(subs),J.subs(subs)
t,z,p=s.symbols('t z p')
# horizon norm squared, at fixed generator angular velocity
om=a*X/(t*t+a*a)
v=s.Matrix([1,om])
norm=(v.T*A*v)[0]
Mt=M+D.subs(r,t)/(2*t)
assert s.cancel((norm.diff(r).subs(r,t)+D.diff(r).subs(r,t)*rho.subs(r,t)/(t*t+a*a)**2).subs(M,Mt))==0
print("kappa = abs(Delta')/(2*(r_h^2+a^2)) for each simple horizon")
# log gauge G=W/D, multiplied out
E,W,T=s.symbols('E W T',cls=s.Function)
f=s.Function('f')(r)
H=W(r)/E(r)
assert s.expand((E(r)*(f.diff(r)+H*f)).diff(r)+H*E(r)*(f.diff(r)+H*f)+T(r)/E(r)*f-
 (E(r)*f.diff(r,2)+(E(r).diff(r)+2*W(r))*f.diff(r)+(W(r).diff(r)+(W(r)**2+T(r))/E(r))*f))==0
# affine Mobius r=o+d*z, root o, P3,Q2. verify coefficient of z^(n-1)
d=s.symbols("d",nonzero=True)
Y=s.symbols('y:4')
P=s.symbols('p:4')
C=(0,)+s.symbols('q:3')
v=s.symbols('v:12')
F=sum(c*z**i for i,c in enumerate(v))
op=sum(z**k*(Y[k]*d*z*F.diff(z,2)/d**2+P[k]*F.diff(z)/d+(C[k]*F/d/z if k else 0))*d**k for k in range(4))
for n in range(1,len(v)):
    assert s.expand(d*op).coeff(z,n-1).expand()==s.expand(sum(d**k*((n-k)*((n-k-1)*Y[k]+P[k])+C[k])*v[n-k] for k in range(min(n,3)+1)))
# nonaffine chart r=(o+e*z)/(1+z) with e another root
o,e,j,k=s.symbols("o e j k")
x=(o+e*z)/(1+z)
assert s.cancel((x-o)*(x-e)*(x-j)*(x-k)*(1+z)**4+(e-o)**2*z*(o-j+(e-j)*z)*(o-k+(e-k)*z))==0
print("affine Mobius four-term recurrence and nonaffine divisor verified")
for V,U in [(D,K**2/D-L-b*h*r*r),(B,L-J**2/B-b*h*a*a*u*u)]:
    y=r if V==D else u
    assert s.simplify(s.limit(y**2*(p*(p-1)/y**2+p*V.diff(y)/(V*y)+U/V),y,s.oo)-p*(p+3)-b)==0
print("infinity powers in original variable p^2+3p+b=0")
# Nonaffine pullback of a quartic with two designated roots.
a4,nu=s.symbols('a4 nu')
Y0=a4*(x-o)*(x-e)*(x-j)*(x-k)
A0=s.cancel(Y0/x.diff(z)**2)
assert s.degree(A0,z)==3 and A0.subs(z,0)==0
P0=sum(P[n]*x**n for n in range(4))
V0=sum(C[n+1]*x**n for n in range(3))
B0=s.cancel((1+z)*(P0/x.diff(z)-A0*x.diff(z,2)/x.diff(z)))
C0=s.cancel((1+z)**2*V0)
assert s.degree(B0,z)<=3 and s.degree(C0,z)<=2
num=nu*(nu-1)*A0+nu*B0+C0
assert s.simplify(num.subs(z,-1)-(o-e)**2*(nu*(nu+1)*a4-nu*P[3]+C[3]))==0
assert s.degree(s.cancel((num-num.subs(z,-1))/(z+1)),z)<=2
print("nonaffine Mobius gauge polynomial degrees 4,3,2 after indicial cancellation")
