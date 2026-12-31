"""Independent log-radius derivation from the radial constraint and angular Euler equation."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as s
x,D,P,i,y,j,t,a,b,z=s.symbols('x D P i y j theta a b z')
h=1-2*x
u=x+P
def dot(f):
    return s.diff(f,x)*(D-x)+s.diff(f,D)*(2*D-i*(D+P)*u/h)+s.diff(f,P)*(2*P-(D+P)*u/h)
def check(name,v):
    assert s.cancel(s.together(v))==0,(name,s.factor(v))
    print(name,'OK')
# 2K from rr, 2 dot K from off-diagonal. H, dot H, ddot H treated as independent.
H,G,U=s.symbols('H G U')
F=(1+P-D)/h
B=(5*D+9*P+(D+P)*i-6)/h-4*u**2/h**2
k0=2*u**2/h+2+2*x-D-P
check('electric reduction',u*U+(dot(u)+k0)*G+dot(k0)*H-2*G-4*u*H/h-u*(U+F*G+B*H))
Y=2*(1-x)/h
N=D*(5-8*x)+P*(11-28*x-4*P)+h*(D+P)*i
check('source',h**2*(dot(Y)+Y**2+F*Y+B)-N)
v=(D+P-2*x)/u-u/h
check('supersolution',h**2*(dot(v)+v**2+F*v+B)-(3*D*h+5*P-3*P**2-16*P*x+5*x**2+4*x-4))
delta=s.Rational(81,3712)*x**5/h**3
check('lower barrier',x*s.diff(delta,x)-(5-4*x)*delta/h)
check('Buchdahl differential',dot(u/h)+u/h*(u/h-2+dot(h)/(2*h))-(D-3*x)/h)
YB=(3-4*x)/h
check('odd source',h**2*(YB-YB**2+((D+P)*YB+6-4*x+2*t*(D+P))/h-dot(YB))-(P-D+2*(t+1)*h*(D+P)))
R=3-6*x+2*x**2
Y0=6*(1-x)/R
check('scalar source',h*R**2*(-Y0**2-F*Y0+6/h-dot(Y0))/6-D*x*(2*x**2-2*x+1)-P*(2*x**3-8*x**2+9*x-3))
# Axial 4D mixed Einstein tensor derived without inserting a matter relation.
r,c=s.symbols('r c',positive=True)
A,f,w=[s.Function(q)(r) for q in ['A','f','w']]
J=1-c*c
S=J*3*c
g=s.diag(-A,1/f,r*r/J,r*r*J)
gi=g.inv()
dh=s.zeros(4)
dh[0,3]=dh[3,0]=w*S
Z=range(4)
def d(m,k):return s.diff(m,r) if k==1 else s.diff(m,c) if k==2 else 0
def gamma(m,k,l,n):return (d(m[k,l],n)+d(m[k,n],l)-d(m[l,n],k))/2
from itertools import product
T=list(product(Z,repeat=3))
C={(k,l,n):gamma(g,k,l,n)*gi[k,k] for k,l,n in T}
V={(k,l,n):gi[k,k]*(gamma(dh,k,l,n)-sum(dh[k,p]*C[p,l,n] for p in Z)) for k,l,n in T}
def dr(q,l,n):return sum(d(q[k,l,n],k)-d(q[k,l,k],n) for k in Z)
def quad(a,b,l,n):return sum(a[k,k,p]*b[p,l,n]-a[k,n,p]*b[p,l,k] for k,p in product(Z,repeat=2))
def mixed(l,n):
    return gi[l,l]*(dr(V,l,n)+quad(V,C,l,n)+quad(C,V,l,n)-
        sum(dh[l,p]*gi[p,p]*(dr(C,p,n)+quad(C,C,p,n)) for p in Z))
for l,n in product(Z,repeat=2):
    if (l,n) in [(0,3),(3,0)]:continue
    assert s.cancel(mixed(l,n))==0
radial=s.factor(mixed(0,3)*A*2*r**2/S)
print('r^2 2A dG^t_phi/S =',radial)
raw=radial.subs({A.diff(r):2*u*A/(r*h),f.diff(r):2*(x-D)/r,f:h})
check('stationary odd equation',raw-2*(1+t)*(D+P)*w-
      (h*r**2*w.diff(r,2)-(D+P)*r*w.diff(r)-(6-4*x+2*t*(D+P))*w))

