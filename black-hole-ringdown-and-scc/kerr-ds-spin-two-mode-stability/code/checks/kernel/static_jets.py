#!/usr/bin/env python3
"""Independent linearized 4D Schwarzschild–de Sitter dipole check.
Use y=cos(theta), so Ric_{r theta}=−sin(theta) Ric_{r y}.
"""
import sys
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python (-O or -OO)")

from functools import cache
import sympy as s

t,r,y,phi,h,M = s.symbols('t r y phi h M')
x = t,r,y,phi
I = range(4)
A,B,C,w = [s.Function(z)(r) for z in ('A','B','C','w')]
f = 1-2*M/r-h*r**2
g = s.diag(-f,1/f,r*r/(1-y*y),r*r*(1-y*y))
k = g*s.diag(A*y,B*y,C*y,C*y)
k[0,3] = k[3,0] = g[3,3]*w


def check(z, label):
    z = s.cancel(z)
    if z != 0:
        raise ArithmeticError(f'{label} residual {s.factor(z)}')


def gamma1(G,a,i,j):
    return (G[a,j].diff(x[i])+G[a,i].diff(x[j])-G[i,j].diff(x[a]))/2


@cache
def gamma(a,i,j):
    return s.cancel(gamma1(g,a,i,j)/g[a,a])


@cache
def delta(a,i,j):
    # Vary the raised index and the first-kind Christoffel symbol.
    return s.cancel((gamma1(k,a,i,j)-sum(k[a,b]*gamma(b,i,j) for b in I))/g[a,a])


@cache
def curvature(a,b,i,j,dot):
    # R^a_{b i j} and its first variation, computed in coordinates.
    def term(i,j):
        if dot:
            return delta(a,j,b).diff(x[i])+sum(
                delta(a,i,u)*gamma(u,j,b)+gamma(a,i,u)*delta(u,j,b) for u in I)
        return gamma(a,j,b).diff(x[i])+sum(gamma(a,i,u)*gamma(u,j,b) for u in I)
    return s.cancel(term(i,j)-term(j,i))


def sectional(i,j):
    K = curvature(i,j,i,j,False)/g[j,j]
    lower = sum(k[i,u]*curvature(u,j,i,j,False) for u in I)
    raised = g[i,i]*curvature(i,j,i,j,True)
    return s.cancel((lower+raised)/(g[i,i]*g[j,j])-K*(k[i,i]/g[i,i]+k[j,j]/g[j,j]))


def einstein(i,j):
    return s.cancel(sum(curvature(a,i,a,j,True) for a in I)-3*h*k[i,j])


Ery = einstein(1,2)
check(2*r*r*f*Ery+r*r*f*(A.diff(r)+C.diff(r))-(r-3*M)*A
      -(r-M-2*h*r**3)*B,"Einstein_ry")
check(sectional(2,3)-f*(B-r*C.diff(r))*y/r**2,"K_yphi")
fixC = {C.diff(r):B/r,C.diff(r,2):(B/r).diff(r)}
for j in (2,3):
    check(sectional(1,j).xreplace(fixC)-3*M*B*y/(2*r**3),"K_rj")
    check((sectional(0,j)-y*(3*M*A/(2*r**3)+f*Ery/r)).xreplace(fixC),"K_tj")
print("PASS polar dipole E_ry and five sectional variations")
check(einstein(0,3)+f*(1-y*y)*(r**4*w.diff(r)).diff(r)/(2*r*r),"Einstein_tphi")
print("PASS axial dipole E_tphi = -f(1-y²)(r⁴w')'/(2r²)")
print("STATIC_JETS PASS")
