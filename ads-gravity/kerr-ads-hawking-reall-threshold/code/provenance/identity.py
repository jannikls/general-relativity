"""Symbolic dictionary for the PC-18 comparison.  No external source execution."""
from sympy import symbols, diff, cancel, together, Rational

def check(label, lhs, rhs):
    residue = cancel(together(lhs - rhs))
    if residue != 0:
        raise ArithmeticError((label, residue))
    print("PASS",label)

# All lengths in AdS units. u is minus the polar cosine in the issue.
u, a, m, t, x, R, L = symbols("u a m t x R L")
q, b, d, Xi = R**2, 1+a**2, 1-a, 1-a**2
B = (1-u**2)*(1-a**2*u**2)
G = m*Xi-a*t*(1-u**2)+diff(B,u)
H = (3*a+(2*d+t)/(1+u))/(1+a*u)
J = H-G/B
# Issue 11457 pinned SOLUTION.md, lines 168-172, logarithmic derivative
Jpc = (m+2)/(2*(1+u))-(m-2)/(2*(1-u)) + (m+2)*a/(2*(1-a*u))-m*a/(2*(1+a*u))
check("angular multiplier difference for all m >= 2",J-Jpc,
      (1+a)*(t-m*d)/((1+u)*(1-a*a*u*u)))
check("threshold angular multiplier for all m >= 2",J.subs(t,m*d),Jpc)
def remainder(j):
    return G**2/B-8*a*t*u-Rational(3,2)*diff(B,u,2)-t**2-b+6*a-diff(B*j,u)-B*j**2
Omega = a+t/m
pc = ((m-2)*d**2 + 2*(m-1)*a*d*(1-u)/(1+a*u)
       + Xi/(1-a*a*u*u)*(1-Omega)*((1+Omega)*m*m+4*m*a*u))
check("reflected angular PC-18 remainder after eigenvalue shift",remainder(Jpc),pc)
check("threshold remainder for all m >= 2",remainder(J).subs(t,m*d),
      pc.subs(t,m*d))
# Issue's radial field is sqrt(A) times the balanced field.
r = R/x
M = (q+a**2)*(1+q)/(2*R)
Delta = (r*r+a*a)*(1+r*r)-2*M*r
F = q+b*x**2-(q+b+a*a/q)*x**3+a*a/q*x**4
P = (1-x)**2*(1+2*x)
weight = (r-R)**2*(r+2*R)*r/Delta
check("radial multiplier divided by field factor",weight,q*P/F)
check("radial logarithmic derivative",diff(weight,x)/weight,diff(P,x)/P-diff(F,x)/F)
s = L-b-2-a**2-t*t
h = 2+a**2+(6*q*r+6*M)/(r+2*R)
g = (6*(q-a)+3*x*(d**2+(q-a)**2/q))/(1+2*x)
check("radial lower bound and strictness term",s+h,L-t*t-b+6*a+g)
check("radial frequency correction",1-(r*r-q)**2/Delta,
      x*x*(1-x)*(b+2*q+(q-a*a/q)*x)/F)
