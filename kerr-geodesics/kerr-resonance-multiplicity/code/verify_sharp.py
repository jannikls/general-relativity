"""Exact symbolic checks of the gap chart, barriers and scaled derivative system."""
if not __debug__: raise RuntimeError("remove -O")
import sympy as s
from elementary import bernstein,prove,x,y
def zero(e):
    assert s.cancel(e)==0
d,q,p,n,j,k,u=s.symbols("d q p n j k u")
l,b,H,t=s.symbols("l b H t")
a=d*d*q
z=1-2*d+a
h=p*p-a*n
r=p/(d*q)
N=n/q
B=1-2*p+a*n
b0=1-3*(1-a)*(B-n)/2
j0=d*d+(1-a)*(2*d*r+(1-a)*N)
zero(b0-(3*j0*q-1)/2)
u0=1+d*(4*d-2)-3*a+2*r*(1+q*d*(-3+d*(3-4*d+3*d*q)))+N*(4+q*(-3-4*d+a*(6-4*d+d*d*(4-3*q))))
# R(1+l*t)/(H*l^2)
R=(p-t)*(1-p+t)*(1-2*(1-d)*(1-p+t)+z*(1-p+t)**2)
W=a+2*p*(d-a)+p*p*z
U=(1-2*p)*W+2*p*(1-p)*(d-a+p*z)
zero(R.subs(t,0)-p*(1-p)*W)
zero(R.diff(t).subs(t,0)+U)
# I'=2(J-6+6w)-12w(1-spin^2)
zero(-R.diff(t,2).subs(t,0)-12*z*h-d*(2*b0*(4-3*q)-3*q*u0))
h1=1+(1-a)*n-4*(1-d)*B
dd=b0-d*h1
ap=4*a*(1-d)+n*(-4*d*a*a+6*a*a-6*a+4*d)+p*(8*d*a-10*a+2)
zero(2*d*q*dd+d*q*u0-ap)
# Check nonnegativity at the affine endpoints.
for pp in [0,s.Rational(1,2)]:
    for nn in [0,1]:
        t0=ap.diff(n) if nn else ap.subs({n:0,p:pp})
        # Strictness for a prime is supplied by the elementary inequalities in the paper.
        t0=t0.subs({d:3*x/4,q:y})
        prove(bernstein(t0))
        assert not s.Poly(t0.subs(x,s.Rational(31,32)),y).is_zero
for pp in [0,s.Rational(1,2)]:
    d0=s.Rational(93,128)
    for expr in [dd.subs({p:pp,n:0}),dd.diff(n)]:
        M=bernstein(expr.subs({d:d0,q:(2*d0-1)/d0**2+x*(1-(2*d0-1)/d0**2)}))
        assert min(map(min,M))>0
        print("barrier d",d0,"p",pp,"min",min(map(min,M)))
print("gap and barrier identities passed")
# D d/dQ on dimensionless variables
B=(3*j*q-1)/2
J=j*((4-6*q)*j-3*u+2)+4*k
K=(-B-2*u)*k
U=j*(j*(16+q*(27*q/2-30))+(3*q/2-8)*u+4-3*q)+(16-12*q)*k+u*(s.Rational(3,2)-u)-s.Rational(1,2)
def dot(f):
    return sum(f.diff(z)*v for z,v in ((q,q*u),(j,J),(k,K),(u,U)))
I1=2*B*(4-3*q)-3*q*u
B1=3*B*(9*q-8)+9*q*u
zero(dot(I1)+B*I1-2)
zero(dot(B1)+2*B*B1-3*I1-54*k*q*q) # B''=3I'+108w(1-a^2)
bp=3*q*(j*((4-6*q)*j-2*u+2)+4*k)/2
zero(dot(B)-bp)
zero(dot(U)-((j*(32+q*(27*q-60))+(3*q/2-8)*u+4-3*q)*J+(j*((27*q-30)*j+3*u/2-3)-12*k)*q*u+((3*q/2-8)*j-2*u+s.Rational(3,2))*U+(16-12*q)*K))
zero(dot(bp)-3*q*(u*(J+j*u)+(2+(8-12*q)*j-2*u)*J-6*j*j*q*u-2*j*U+4*K)/2)
zero(s.det(s.Matrix([I1,B1]).jacobian([j,u]))-81*q**3/2)
print("PF determinant",s.factor(s.det(s.Matrix([I1,B1]).jacobian([j,u]))))
i=s.symbols("i")
zero(16*(4*i+1)*(4*i+3)/(16*(i+1))-13*i-3-3*i*i/(i+1))
print("scaled vector field and hypergeometric inequality passed")
