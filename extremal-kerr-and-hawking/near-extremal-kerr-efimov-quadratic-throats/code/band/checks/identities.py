"""Exact polynomial and rational identities, no floating-point evaluation."""
import sympy as S
s,z,w,x,d,u,e,a,A,L=S.symbols('s z w x d u e a A L')
def prove(expr):
    assert S.cancel(expr)==0, S.factor(expr)
P=1+z
def deriv(f):return S.diff(f,z)+S.diff(f,A)*(1/P-A)/(2*z)
g=(5+3*z)/(4*P**2)+3*A/4
W=(3*z*z+2*z+3-3*(1-z)*P**2*A)/(16*z*z*P)
prove(5*W+2*z*deriv(W)-g)
# Differentiate angular primitive independently.
primitive=x*(5+3*(s*x)**2)/(4*(1+(s*x)**2)**2)+3*S.atan(s*x)/(4*s)
prove(primitive.diff(x)-2/(1+(s*x)**2)**3)
# Epsilon is half the horizon separation. Rescale temperature by 2 pi.
m=1/(2*P)
W1=-g
W2=-m*g+(6*g+2*z*deriv(g))/2-2*z*m*deriv(W)
dc=-2*P**2*(1-z)**2*(W2+2*W1/P)
br=3*P**2*(20*z**3+z*z-5)*A+60*z**4+103*z**3+37*z*z+25*z+15
prove(dc+(1-z)**2*br/(16*z*z*P))
assert S.limit(dc.subs(A,1-z/3+z*z/5+w*z**3),z,0)==-2
prove(dc.subs(z,1))
# b^2=z/(1-z), b sqrt(1+b^2)=s/(1-z)
b=z/(1-z)
bps=-2-(1233*(2*b+1)**2*A*(1-z)-(-463+3080*b+7960*b*b+3184*b**3))/(720*(b+1)**2*(2*b+1))
prove(bps-(S.Rational(19,90)-137*P*(1-z)**2*g/60))
print('BPS and fixed J,Q free-energy coefficient identities passed')
# Exterior transport, using x=r-1 and d=angular eigenvalue - mu^2.
D=x*x-e*e
A=d*(d+2)+6*u*e*e-4*u*d*x+2*u*(2*u-2-d)*x*x+4*u*u*x**3+u*u*x**4
V=6+d-u*x*(2+x)
f=S.Function('f')(x)
G=D*f.diff(x,2)+6*x*f.diff(x)+V*f
L2=A*G-D*A.diff(x)*f.diff(x)+(D*A.diff(x,2)-4*x*A.diff(x))*f
prove(L2.diff(x)-A*(G.diff(x)-4*u*(1+x)*f))
print('Static radial first integral passed')
# Second route to the area zero. Expand Gamma^-3 in the positive powers
# of t(1-x^2), integrate each polynomial, and majorize the geometric tail.
from fractions import Fraction as Q
def area_enclosure(s):
    z=s*s
    r=1+z
    t=z/r
    assert 0<t<Q(1,2)
    w=total=Q(1)
    for n in range(1,182):
        w*=2*t*(n+2)/(2*n+1)
        total+=w
    # Ratios 2t(n+2)/(2n+1) decrease. All subsequent ones are below 2/3.
    assert 2*t*184/365<Q(2,3)
    v=Q(137,30)*((1-z)/r)**2
    return Q(19,90)-v*(total+2*w), Q(19,90)-v*total
center=Q('0.889672746939856200651036367872305660034445644')
err=Q('2e-46')
assert area_enclosure(center-err)[1]<0<area_enclosure(center+err)[0]
print('Independent rational area-zero bracket passed')
