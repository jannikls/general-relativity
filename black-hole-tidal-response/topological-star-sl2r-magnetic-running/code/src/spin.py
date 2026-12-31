"""Dipole integral, slow solution and ACMC extraction from the published metric block."""
from reduce import *
o,u,y=[S.Function(name)(r) for name in ['o','u','y']]
d=lambda a:a.diff(r)
# In the rescaled variables o below is the physical shift divided by p, u is the physical U.
B=r*(r-b)
A=B*r**2
W=r*r*o
V=u-P*o
q=y
e=odd(W,V,0,q).subs(L,2)
eq1=d(A*d(o))-4*r*u/(r-s)
eq2=-d(B*d(V))+2*r*u/(r-s)+4*lam*P*d(y)
assert rat(-e[0]/r/(r-s)-eq1)==0
assert rat(e[1]/(r*(r-s))-eq2)==0
I=-B*d(V)+A*d(o)/2+4*lam*P*y
assert rat(d(I)-eq2-eq1/2)==0
C=r**2/2+P
assert rat(I.subs(lam,0)-B*(C*d(o)-d(u)))==0
assert rat(d(u*A*d(o))-u*eq1-A*d(o)*d(u)-4*r*u*u/(r-s))==0
print('dipole differential integral, lambda=0 energy identity OK')
# q_cap=Omega/sqrt(3), I_infty=3J/p
om=S.Symbol('Omega')
J=4*lam*P*om*S.sqrt(3*b*s)/2/(3*S.sqrt(3))
assert S.simplify(J-lam*(b*s)*S.sqrt(b*s)*om/2)==0
print('signed spin',J)
# Use s=z^2 b and a_s=z a_b to keep the slow metric test rational.
z,t=S.symbols('z a_b',positive=True)
ph=S.sqrt(3)*b*z/2
sol=[-s*z*t/(ph*r),ph*z*t/r**2,b*t/(S.sqrt(3)*r),-t/(S.sqrt(3)*r**2)]
res=odd(*sol).subs({s:z*z*b,L:2})
assert all(rat(x.subs(lam,-1))==0 for x in res)
assert all(rat(res[j].subs(lam,1))!=0 for j in [1,3])
assert rat(z**3*b*t/2-(-1)*(z*b)**3*(-t/b**2)/2)==0
print('RTS residuals for orientation lambda=-1 OK, +1 fails in both gauge equations')
# Use the exact block through inverse cubic order. The omitted metric terms
# proportional to Sigma^-2 start at inverse quartic order, even after the boost.
a2,xi,ct,v=S.symbols('alpha2 xi cT invR')
# jet of r/Sigma in ACMC, using R²=r²-alpha²(1-c²), rc=R cT
inv_r=v-a2*(1-ct**2)*v**3/2
D=inv_r+a2*ct**2*v**3
assert rat(D-v-a2*S.legendre(2,ct)*v**3)==0
tt=-1+(s-b*xi**2)*D/(1-xi**2)
yy=1+(s*xi**2-b)*D/(1-xi**2)
ty=(s-b)*xi*D/(1-xi**2)
# jet algebra of (tt yy - ty²)/sqrt(yy)
B0=yy-1
g4=(tt*yy-ty**2)*(1-B0/2+3*B0**2/8-5*B0**3/16)
def coefficient(n):
    return S.factor(S.diff(g4,v,n).subs(v,0)/S.factorial(n))
mass=coefficient(1)/2
M2=S.factor(S.expand(coefficient(3)).coeff(ct,2)/3)
assert rat(M2-a2*mass)==0
assert rat(mass.subs(xi,0)-(b+2*s)/4)==0
ratio=S.factor(M2.subs(xi,0)*mass.subs(xi,0)/(a2*s**3/(4*(b-s))))
assert rat(ratio-(b-s)*(b+2*s)**2/(4*s**3))==0
print('boosted M',mass,'M2',M2,'slow ratio',ratio)
