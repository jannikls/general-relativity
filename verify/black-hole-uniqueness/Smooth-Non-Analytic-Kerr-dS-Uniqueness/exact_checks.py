import sys
if sys.flags.optimize:
    raise SystemExit("Unoptimized Python required")
"""Independent algebra for the radial argument, the stationary Killing form and the PC-3932 comparison."""
import sympy as sp

def zero(name, expr):
    assert sp.cancel(expr) == 0, name
    print('EXACT', name, '= 0')

r,p,a,h,M,b,c,e,l,t = sp.symbols("r p a h M b c e l t", real=True)
S = r*r+p*p
Q = (r*r+a*a)*(1-h*r*r)-2*M*r
P = (a*a-p*p)*(1+h*p*p)
R = sp.Matrix([[1,p*p],[-1,r*r]])
G = R.T*sp.diag(-Q,P)*R/S
zero('det G + Q P', G.det()+Q*P)
# At the equator the first transverse derivative of the orbit block vanishes.
assert G.diff(p).subs(p,0)==sp.zeros(2)
f = G*sp.Matrix([b,c])/2
fr = f.diff(r).subs(p,0).applyfunc(sp.cancel)
fpp = f.diff(p,2).subs(p,0).applyfunc(sp.cancel)
E = b*(h*r-M/r**2)+a**2*c/r
B2 = a*a*c*c*Q/r**2
H = b*(2*h+M/r**3)+(h*a*a-1)*c
D = B2-E**2
zero('equator real Killing invariant / 4 minus D', (fr.T*G.subs(p,0).inv()*fr)[0]*Q/r**2-D)
zero('transverse wedge derivative plus 2(D/r+EH)', -2*fr.row_join(fpp).det()/r**2+2*(D/r+E*H))
zero('static-radius shifted obstruction', (D-a*a*c*c*(Q-a*a)/r**2).subs(M,h*r**3))
zero('E at a horizon', (E+b*Q.diff(r)/(2*r*r)-a*a*(c-b/r**2)/r).subs(M,(r*r+a*a)*(1-h*r*r)/(2*r)))
# Coordinate inverse with covector (-e,l) and p momentum t.
adj = sp.Matrix([[G[1,1],-G[0,1]],[-G[1,0],G[0,0]]])
v = sp.Matrix([-e,l])
Pr = e*r*r-l
K = P*t*t+(l+p*p*e)**2/P
phi = (K-Pr**2/Q)/S
zero('Hamiltonian inverse block', S*((v.T*adj*v)[0]/(-Q*P)+P*t*t/S-phi))
zero('radial Hessian before null restriction',
     -Q*S*phi.diff(r)-4*r*e*Pr+Q.diff(r)*K-(S*Q.diff(r)+2*r*Q)*phi)
# Independent arithmetic for example in the near-Nariai test
J=sp.Rational
m=J(22609099,114000000)
qc=Q.subs({h:1,a:J(1,10),M:m})
rc=J(57,100)
assert qc.subs(r,0)>0>qc.subs(r,J(1,10)) and qc.subs(r,J(113,200))==J(1861727,91200000000)
assert qc.subs(r,rc)==0 and qc.diff(r).subs(r,rc)<0 and m-rc**3==J(1497097,114000000)
print('EXACT near-Nariai root isolation by signs PASS')
# U_G=Q u in PC-3932 II.5 (G1), on the open rectangle.
u=sp.Function('u')(r)
zero('G1 radial conjugation',-Q*((Q*u).diff(r)/Q).diff(r)+(Q*u.diff(r)).diff(r)-(Q.diff(r)**2/Q-Q.diff(r,2))*u)
zero('G1 angular square in p',P.diff(p)**2/P-4*(1+h*p*p)*(a*a-p*p)*(h*p/(1+h*p*p)-p/(a*a-p*p))**2)
zero('G1 scalar remainder',2*(1-h*a*a)+6*h*r*r+18*h*p*p-Q.diff(r,2)-18*h*S)
zero('Chambers-Moss scalar remainder',Q.diff(r,2)+P.diff(p,2)-6*h*S+18*h*S)
print('SymPy',sp.__version__,'independent algebra PASS')
