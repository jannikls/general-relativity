"""Translate Matyjasek arXiv:1811.00993, (53)-(56), remove common prefactor.
Check the full scalar stress, then use Einstein's linearized equations."""
from sympy import symbols,expand,cancel,diff,Rational as R
from cartan import dot,require
u,xi=symbols('u xi')
D=u**2+u+1
p=[-u/D,u*(1+u)/D,(1+u)/D] # upper branch in (7)
a=p[0]; beta=p[1]-p[2]
z=-p[0]*p[1]*p[2]
def identity(x,label):
    d=cancel(x); print(label,d)
    require(d==0,label,d)
identity(beta**2-1-2*a+3*a*a,'branch')
T00=(-a**6+2*a**5-a**4)/21+16*(a**3-a*a)/35+32*(a*a-a**3)*xi/15
def T1(a):
    return (a**6+6*a**5-55*a**4-152*a**3+200*a**2)/105+32*(a**4+3*a**3-4*a**2)*xi/15
def T2(b):
    return (a**6-6*a**5+(29-4*b)*a**4-(244+16*b)*a**3+(220+20*b)*a**2)/105+16*(-a**4+(b+10)*a**3-(b+9)*a**2)*xi/15
P=[T1(a),T2(beta),T2(-beta)]
r=-8*z*(4-15*z)
c=R(148,315)-32*xi/15
identity(-T00-r/2520-c*z,'density remainder')
for i,b in enumerate(p):
    J=-8*z*(3*b**3+21*b**2+4*b-8)
    identity(P[i]-J/2520-c*z*(b+4),'pressure remainder '+str(i+1))
identity(dot(p,P)+5*T00,'conservation')
T=[diff(b,u) for b in p]
B=u**3*(u-1)*(u+1)**3*(u+2)*(2*u+1)/D**5
ratio=cancel(-dot(T,P)/(4*dot(T,T)*B))
print('projected angular displacement/B in units of scalar prefactor',ratio)
require(ratio==R(24,2520))
print('PASS')
