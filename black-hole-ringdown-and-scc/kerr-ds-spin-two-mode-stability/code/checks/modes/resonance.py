"""Static exceptional rows, directly from H, not from either recurrence."""
import sympy as sp
t,L,u,v,w=sp.symbols('t L a0 a1 a2')
print('x=0, c=2, m=omega=0. Original solution f = t^(-1) F, F = a0+a1*t+a2*t^2+...')
for end,r in [('event, s=+2',1+t),('cosmological, s=-2',2-t)]:
 D=-(r+3)*r*(r-1)*(r-2)/7
 f=u/t+v+w*t
 # t*D*(H_s-L) f, inward coordinate, vanishing q
 E=sp.Poly(sp.cancel(t*(D*sp.diff(D*sp.diff(f,t),t)+
                 (-sp.diff(D,t)**2+D*(sp.diff(D,t,2)*sp.Rational(3,2)-L))*f)),t)
 assert E.nth(0)==0 and E.nth(1).coeff(v)!=0 and E.nth(2).coeff(w)==0
 a1=sp.solve(E.nth(1),v)[0]
 obstruction=sp.factor(E.nth(2).subs(v,a1))
 ratio=sp.cancel(obstruction/(u*(L**2-1)))
 assert ratio.is_Rational and ratio!=0
 print(end,'a1 =',a1,'order 2 residual',obstruction)
 for l in [-1,1,5]:
  print('  L =',l,'free a0?',obstruction.subs(L,l)==0,'free a2? yes')
print('Later diagonal D_t(0)^2*j*(j-2) is nonzero for j >= 3, exchanged diagonal proportional to j^2.')
print('PASS local dimension mismatch for L = +-1 (nonphysical), obstruction for the physical spherical L = 5.')

# Compare a singular first row at non-real frequency, using the Heun normalization.
r=sp.symbols('r')
D=-(r+3)*r*(r-1)*(r-2)/7
def exponent(j):
    return sp.cancel(sp.I*j**2*(2*sp.I/7)/sp.diff(D,r).subs(r,j))
Y,E,F=map(exponent,(1,0,-3))
assert (Y,E,F)==(-sp.Rational(1,2),0,-sp.Rational(3,10))
T=sp.Rational(8,3)
Z=T/(T-1)
nu=T*(4*Y-1)*(-Y-E-F/Z)+(T+1)*(Y+1)-sp.Rational(7,3)*L
assert 1-2*Y-2==0 and T*(1-2*Y-2*E)==sp.Rational(16,3)
assert sp.expand(3*nu+11+7*L)==0 and nu.subs(L,-sp.Rational(11,7))==0
print("PASS first-row mismatch at omega = 2i/7 with accessory",nu,"and switched coefficient",T*(1-2*Y-2*E))
