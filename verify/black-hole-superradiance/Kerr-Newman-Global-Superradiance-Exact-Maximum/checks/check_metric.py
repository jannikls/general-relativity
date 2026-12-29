if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Direct coordinate divergence and pullback of a single arbitrary Leaver monomial."""
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
import sympy as s
a,c,r,t,x,f,m,w,u,L=s.symbols('a c r t x phi m w mu2 lambda')
one=s.Integer(1)
D=r*r-2*r+a*a+c
X=1-x*x
P=r*r+a*a*x*x
A=r*r+a*a
# Construct the BL components in the order r,x,t,phi by expanding the two squares.
metric=s.diag(P/D,P/X,0,0)
for factor,basis in ((-D/P,[0,0,1,-a*X]),(X/P,[0,0,a,-A])):
    metric+=factor*s.Matrix(basis)*s.Matrix([basis])
def check(z):
    z=s.cancel(z)
    assert z==0,z
check(metric.det()+P**2)
inverse=metric.inv().applyfunc(s.cancel)
rad=s.Function('R')(r)
ang=s.Function('Z')(x)
mode=rad*ang*s.exp(s.I*(m*f-w*t))
coords=(r,x,t,f)
grad=s.Matrix([s.diff(mode,j) for j in coords])
density=P*inverse*grad
raw=sum(s.diff(h,j) for h,j in zip(density,coords))/mode-P*u
K=w*A-a*m
pot=K**2/D-u*r**2-L-a*a*w**2+2*a*m*w
Rop=s.diff(D*s.diff(rad,r),r)/rad+pot
Zop=s.diff(X*s.diff(ang,x),x)/ang+L-m*m/X-a*a*(u-w*w)*x*x
check(raw-Rop-Zop)
print('PASS BL metric determinant, inverse and arbitrary 4D KG divergence = angular + radial')
b,z,k,n=s.symbols('b z k n')
p=1+b
r_of_z=1+b*(1+z)/(1-z)
subs={r:r_of_z,c:1-b*b-a*a,u:k*k+w*w}
Dz=s.cancel(D.subs(subs))
check(Dz/s.diff(r_of_z,z)-2*b*z)
ph=(w*(p*p+a*a)-a*m)/(2*b)
beta=-s.I*ph
h=k-w*w/k
# Euler derivative of z^n times the ingoing and recessive factors.
G=n+beta-(1+h)*z/(1-z)-k*z*s.diff(r_of_z,z)
applied=(1-z)**2*(G**2+z*s.diff(G,z))/z+pot.subs(subs)
B=1+2*beta
E=2*(beta+h)
F=E**2/4+(ph-2*w)**2
V=4*ph*p*w-(k*k+w*w)*p*p-L-a*a*w*w+2*a*m*w-B*(1+h+2*b*k)
diag=V-2*n*n-n*(1+B+E+4*b*k)
check(applied-n*(n+B-1)/z-diag-((n+1)**2+(n+1)*E+F)*z)
print('PASS z^n transport for arbitrary n,m,b,a,k,w. Read the superdiagonal at n+1 and subdiagonal at n-1.')
# Direct check of the slope equations without any angular diagonal approximations.
y,g,v,d,R=s.symbols('sigma gamma nu delta lambda_R',real=True)
P0=s.symbols('rho',real=True)
r1=1+b+P0
l=P0+2*b
H=2*r1-c
J=2*P0*y-(a*m-(2+2*b-c)*y)
vr=P0/l*(R+y*y*(d*r1*r1-H)+g*g*H)+(g*g*H*H-J*J)/l**2
di=P0/l*y*(r1*r1+H+a*a*v)+H*J/l**2
lhs=-P0*pot.subs({w:y+s.I*g,u:y*y*(1+d)-g*g,L:R-2*s.I*a*a*y*g*v,r:r1})/l
check((lhs-vr+2*s.I*g*di).subs(c,1-a*a-b*b))
print('PASS Riccati forcing V0-2i gamma D with charge and general m')
