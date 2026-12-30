"""Independent identities with rational constants. No floating point numerics."""
import os
os.environ['SYMPY_GROUND_TYPES']='python'
from fractions import Fraction as Q
import sympy as S
assert __debug__
z,U,q,x,y,m,t,j=S.symbols('z U q x y m t j')
def eq(u):
    assert S.cancel(u)==0,u
# Reverse the two integrals after the substitutions q=1/r, u=q cos(theta).
# J_n = integral_0^1 (1+z u^2)^(-n) du, U=atan(sqrt(z))/sqrt(z).
R=1+z
J1=U
J2=(U+1/R)/2
J3=(1/R**2+3*J2)/4
for n in [2,3]:
    eq(S.diff(x/(1+z*x*x)**(n-1),x)-
       (2*(n-1)/(1+z*x*x)**n-(2*n-3)/(1+z*x*x)**(n-1)))
W=S.cancel((J3-(J1-2*J2+J3)/z**2)/2)
eq(W-(3*z*z+2*z+3-3*(1-z)*R**2*U)/(16*z*z*R))
# y=2 pi T. Compute the quadratic coefficient directly in y.
def truncate(expr):
    return S.series(expr,y,0,3).removeO().expand()
M=1+R*y**2/2
a2=z*(1-R*y*y)
r=1+R*y+5*R*y*y/2
eq(truncate(M*M-a2-1+z-(r-M)**2))
eq(truncate((r-M)-y*(r*r+a2)))
eq(truncate(M*M*a2-z))
diff=lambda f:S.cancel(f.diff(z)+f.diff(U)*(1/R-U)/(2*z))
dz=truncate(a2/r**2)-z
coef=lambda e,i:e.expand().coeff(y,i)
w1=diff(W)*coef(dz,1)
w2=diff(W)*coef(dz,2)+diff(diff(W))*coef(dz,1)**2/2
shift=S.cancel(-2*(1-z)**2*(w2-5*R*w1+(15*R**2-25*R/2)*W))
br=3*R**2*(20*z**3+z*z-5)*U+60*z**4+103*z**3+37*z*z+25*z+15
eq(shift+(1-z)**2*br/(16*z*z*R))
eq(shift.subs(z,1))
eq(S.limit(shift.subs(U,1-z/3+z**2/5+q*z**3),z,0)+2)
F=x-x**3+2*x**5/5
eq(S.limit(-8*(F-S.Rational(2,5))/(x-x**3)**2,x,1)+2)
print('Reversed integral and fixed-charge temperature expansion, RN -2 beta, Kerr 0')
# Charge gap. The coarser combination in the preliminary estimate vanishes at Kerr.
eq(4*t*(1-t)+1-6*t+4*t**2-(1-2*t))
assert (1-2*t).subs(t,S.Rational(1,2))==0
p=1-x*x
eq((m+j*x)**2-p*(m*m+m*m*t*t*x*x-2*j*j)-
   ((m*x+2*j)**2/2+((S.Rational(1,2)-p*t*t)*m*m-j*j)*x*x))
eq(4*t*(1-t)+1-6*t+5*t**2-(1-t)**2)
assert Q(20**2,8)-2*20-Q(15,4)>0
print('Kerr charge-gap counterexample and corrected square completion')
# Middle interval. Pairs bound the coefficients of x,w or w,epsilon^2.
b=Q(1,2**48)
u=Q(529,100)
d=Q(46,100)
assert Q(45,100)*Q(245,100)-4*u*d*b>1
assert 4*u*d+4*u*(2*u-2)*b+12*u*u*b*b+4*u*u*b**3<11
assert 140<4*u*(2*u-2-d)<4*u*(2*u-2-Q(45,100))+24*u*u*b+12*u*u*b*b<180
assert (2*d+2+4*u*b+2*u*b*b)*22+12*u<140
assert 4*u*(1+b)*22<500
# a1_L <= C1*x*epsilon^2, a2_L <= C2*x^2*epsilon^2
C1,C2=500+11*140,500+180*140
assert 6/(1-b)<7 and 12/(1-b)**2<13 and C1*b<1
# W uses (6+d0)*w in its numerator. Allow slack in the d-d0 term.
assert (u*(2+b)+44)/(1-b)+180*b+Q(5,2)*11<90
assert (6+d)/(1-b)+Q(5,2)*7<25
assert 22/(1-b)<23
assert 2*(6+d+44*b)/(1-b)**2+Q(5,2)*13<50
assert (22+4*C1*b)/(1-b)+C2*b*b+Q(5,2)*C1*b<27
assert 13+Q(90*100,45)<1000
H=1000*(2*b+Q(1,2**160))
assert H<Q(1,10**11)
assert 2*Q(1,10**8)+2*H+H*(1+2*(Q(46,100)+Q(1,10**8)+3*H))<Q(1,10**6)
print("Quartic curvature counterexample and corrected phase bounds")
# Dipole and quadrupole gaps without assuming a spherical reduction.
for az in [1,2]:
    tmax=Q(3,25)
    cross=2*az+az**2*tmax**2
    tail=(Q(2*az+3,2))**2-6*tmax*az**2-cross
    diag=(Q(2*az+1,2))**2+az*(2-6*tmax)/(az+1)-6*tmax*az**2
    assert min(diag,tail)>0 and tail*diag>cross**2
    print('Azimuth',az,'tail floor',tail,'pivot floor',diag-cross**2/tail)
assert (1-6*tmax+4*tmax*tmax)*9-3+Q(1,4)>0
# Compare products of denominators at the two extreme gaps.
assert 4*u*d**2<2*(2*u-2-d)*Q(45,100)*Q(245,100)
