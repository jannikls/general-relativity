"""Eliminate T in the circular boundary system over the rationals."""
if not __debug__: raise RuntimeError("remove -O")
import sympy as s
H,T=s.symbols('H T')
rho=1+2*T+H*T**2
a2=(1-T)**2*rho
d=(H-3)/(H-1)
g=2*rho/(H-1)
p=1-1/g
h=(1-a2)/g**2
i=(1-T)**2*(H-1)/((H+3)*rho)
f=(H-3)/(H+3)
N=s.factor((p*p-h)/d**2)
j=s.factor(d**2+(1-d**2)*(2*p+(1-d**2)*N))
k=s.factor(2*(1-d)**2*h/d)
u=s.factor((1-d)**2+2*p/d*(1-d)**3+N*(1-d)**4)
B=(3*j-1)/2
L=f*(3*i/4-s.Rational(1,2))
U=-j*j/2+j*(1-13*u/2)+4*k+u*(s.Rational(3,2)-u)-s.Rational(1,2)
Bp=3*(-j*j-j*u+j+2*k)
M=f*f*(s.Rational(1,2)-3*i+87*i*i/32)
F=s.factor(B/2+L+3*u/16)
G=s.factor(Bp/2+B*L+M+3*U/16+9*u*u/512)
P,R=map(lambda x:s.fraction(x)[0],(F,G))
quadratic=((13*H**4+3*H**3-49*H**2-51*H+180)*T**2
           -2*(H-3)*(5*H**3+5*H**2+3*H-45)*T+(H-3)**2*(H**2+15))
assert s.expand(P-3*quadratic)==0
print("circular quadratic",s.collect(s.expand(quadratic),T))
res=s.resultant(P,R,T)
poly=s.Poly(s.cancel(res/(-46656*(H**2-9)**8)),H)
assert poly.degree()==18 and poly.is_irreducible
assert poly.count_roots(4,5)==1
rem=s.Poly(s.prem(R,P,T),T)
assert rem.degree()==1
u1,u0=rem.all_coeffs()
assert s.gcd(s.Poly(u1,H),poly).degree()==0
root=s.invert(s.Poly(u1,H),poly)
tau=(-root*s.Poly(u0,H))%poly
def ev(expr):
    out=s.Poly(0,H,domain=s.QQ)
    for c in s.Poly(expr,T).all_coeffs():
        out=(out*tau+s.Poly(c,H))%poly
    return out
assert ev(P).is_zero and ev(R).is_zero
V=s.Symbol('V')
spin=s.Poly(s.resultant(poly.as_expr(),V-ev(a2).as_expr(),H),V).clear_denoms()[1].primitive()[1]
assert spin.degree()==18 and spin.is_irreducible
assert spin.count_roots(s.Rational('.99344'),s.Rational('.99345'))==1
print("H polynomial",poly.as_expr())
print("V=a^2 polynomial",spin.as_expr())
assert s.Poly(spin.as_expr().subs(V,V**2),V).is_irreducible
print("resultant divisor -46656*(H^2-9)^8; H degree 18 unique in (4,5)")
print("V degree 18 unique in (0.99344,0.99345); a has degree 36")
