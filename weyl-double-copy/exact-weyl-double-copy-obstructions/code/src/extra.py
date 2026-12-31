"""Cross-check scalar reduction and normalization-dependent separated resultant."""
import sympy as s
def check(x):
    assert s.cancel(x)==0,x
rho,rb,mu,pi,pb,tau,e,eb,ab,beta,P=s.symbols('rho rb mu pi pb tau eps eb ab beta P')
Dmu_dpi=rb*mu+pi*(pb-ab+beta)-mu*(e+eb)+P
hess=Dmu_dpi+rho*mu-tau*pi
DDelta=pi*tau-pb*pi+(e+eb)*mu
deltabar=(-beta+ab)*(-pi)+mu*rho+rb*mu
check(hess+DDelta-deltabar-P)
print('general D: box S/(2S) = Psi2, conditional on displayed Ricci and transport equations')
r,w,l1,l2,v=s.symbols('r w l1 l2 v')
delta=r*r-2*r
def op(k,x,l,combine):
    K=x*r*r
    p=2*(k+1)*(r-1)/delta
    q=((K*K-2*s.I*k*(r-1)*K)/delta+4*s.I*k*x*r-l+k*(k+1))/delta
    return (s.together(p),s.together(q)) if combine else (p,q)
def nums(combine):
    p,q=op(1,w/2,l1,combine)
    b,d=op(2,w,l2,combine)
    f=2*v*v+(4/r-2*p+2*b)*v+b/r+d-2*q
    g=f.diff(r)-f.diff(v)*(v*v+p*v+q)
    return [s.expand(s.fraction(s.together(e))[0]) for e in [f,g]]
a,b=nums(False); c,d=nums(True)
print('ratio of cleared numerators',s.cancel(c/a),s.cancel(d/b))
R=s.Poly(s.resultant(c,d,v),r)
print('combined form lowest resultant term',R.terms()[-1])
assert R.terms()[-1][1]==9437184
# Rescaling representative by a completely unrestricted function
from geometry import multiplier,defect,forms
u,v,z,b=s.symbols('u v z b')
X=[u,v,z,b]
H=v*(z+b)+z*b**3+b*z**3
E=s.Matrix([[1,0,0,0],[H,1,b*b,z*z],[0,0,1,0],[0,0,0,1]])
_,middle,last=forms(E)
B=middle-b*(3*z-b)*last/2
f=s.Function('f')(*X)
W=multiplier(X,B)
new=multiplier(X,B*f)
for i,t in enumerate(X):check(new[i]-W[i]+f.diff(t)/f)
assert defect(X,new)==[0,-1,0,0,0,0]
print('Kundt arbitrary function rescaling invariant')
