"""Small exact polynomial check of the independent two-function counterexample."""
import sympy as sp
from math import comb
x,y=sp.symbols('x y')
e=8
U=1+3*x*(1-x)/2
F=1-e*x*U
phi=3*(1-x)**2/2
def jet(z):return z.subs(x,1),2*z.diff(x).subs(x,1)
assert jet(F)==(1-e,e) and jet(phi)==(0,0) and F.subs(x,0)==1
# derivative in s=r/R is 2s d/dx, x=s^2.
D=F.diff(x)
a=D+2*x*D.diff(x)+6*x*D*phi.diff(x)+F*(2*phi.diff(x)+4*x*(phi.diff(x,2)+phi.diff(x)**2))
b=D+2*F*phi.diff(x)
K=sp.Poly(sp.expand(16*(a*a+2*b*b+2*D*D+(e*U)**2)/e**2),x)
print('F',F,'psi',phi,'K R^6/m^2',K.as_expr())
print('jets at matching surface',jet(F),jet(phi))
n=K.degree()
caps=[]
for i in range(4):
    p=sp.Poly(K.as_expr().subs(x,(i+y)/4),y)
    c=[sum(p.nth(j)*comb(k,j)/comb(n,j) for j in range(k+1)) for k in range(n+1)]
    print(i,'Bernstein',c,'upper',max(c),float(max(c)))
    caps.append(max(c))
print('global upper bound',max(caps),float(max(caps)))
assert max(caps)==sp.Rational(20901077,90112)<232
print('PASS')
