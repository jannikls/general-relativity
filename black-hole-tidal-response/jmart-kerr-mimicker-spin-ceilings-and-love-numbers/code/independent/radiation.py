"""Leading EMRI model. Use the on-shell action at fixed frequency and
harmonic generating polynomials in a dummy direction, without tensor arrays."""
import sympy as s
import math
if not __debug__:raise SystemExit('checks required')
Q=s.Rational
r,v,om=s.symbols('r v om',positive=True)
a,b=s.symbols('a b')
# M=1. The perturbing circular action after minimizing in the height.
# The polar force enters linearly. Twice the quadratic action is force^2/stiffness.
force=3*a*om/r**3+3*b/(2*r**5)
height=-r**3*force
L=force**2*r**3/2+a**2/(4*r**6)
at=lambda f:s.expand(f.subs({om:v**3,r:v**-2}))
# dL0/dr=0 on the unperturbed circular orbit. No radius shift is needed in L(on shell).
action=at(L)
energy=v*action.diff(v)/3-action
E=s.expand(-energy.diff(v)/v)
du=at(-r**2*L.diff(r)/3)
z=at(height/r)
dr=s.expand(du+z*z/2)
def extract(expr):
    p=s.Poly(s.expand(expr),a,b,v)
    return [p.coeff_monomial(a**(2-i)*b**i*v**(10+i)) for i in range(3)]
print('z',z,'fractional radii',du,dr,'energy derivative',E)
assert extract(E)==[-171,-195,-Q(231,4)]
assert extract(dr)==[Q(19,2),12,Q(15,4)]
# Contract each source tensor with auxiliary N and remove traces via Laplacian in N.
X=s.Matrix(s.symbols('x y z'));N=s.Matrix(s.symbols('p q w'));p,q,w=N
nx=N.dot(X);xx=X.dot(X);nn=N.dot(N)
ex,ey,ez=s.eye(3).columnspace()
def harmonic(f,k):
    return s.expand(f-nn*sum(f.diff(n,2) for n in N)/(4*k-2))
def norm(f,k):
    return s.expand(sum(c*c*math.prod(math.factorial(m) for m in alpha)/math.factorial(k)
                        for alpha,c in s.Poly(s.expand(f),*N).terms()))
def pair(Y,j):
    # Evaluate a small separated spin pair against a vector-valued test polynomial.
    cur=Y[1].diff(X[0])-Y[0].diff(X[1])
    h=s.symbols('h')
    ev=lambda Z:cur.subs(dict(zip(X,Z)))
    return s.expand((ev(j+h*ez)-ev(j-h*ez))/(8*h)).coeff(h,0)
V=-ey
mass=4*pair(V*harmonic(nx**2,2),s.zeros(3,1))
A=X*nx**2-xx*(X*nn+2*N*nx)/5
mass=s.expand(mass-Q(20,21)*pair(-A.diff(X[1]),s.zeros(3,1)))
octu=harmonic(pair(nx**2*N.cross(X),-ex),3)
assert mass==-Q(4,3)*p*w and norm(octu,3)==Q(16,15)
# At t=0 n=e_x. Odd component is sinusoidal. Differentiate the full orbit.
t=s.symbols('t')
projection=p*s.cos(t)+q*s.sin(t)
I=harmonic((projection+w*z)**2,2)
deviation=mass.subs(p,projection)*a*v**5
third=lambda f:f.diff(t,3).subs(t,0)
def power(m):return s.expand(norm(third(I+m),2)/32-1+4*du)
orbit=power(0)
extra=norm(octu,3)*Q(5,32*84)*a*a*v**10
allterms=s.expand(power(deviation)+extra)
print('boost I(N)',mass,'octupole J(N)',octu,'norm^2',norm(octu,3),'oct power',extra)
print('flux',extract(allterms))
assert extract(allterms)==[Q(7003,336),Q(491,16),Q(681,64)]
def phase(f):
    # d/df proportional to v^-2 d/dv. Invert the second derivative monomial by monomial.
    def dd(j):return j*(j-3)
    return [s.expand(c*Q(dd(-5),dd(5+i))) for i,c in enumerate(extract(E-f))]
g=s.Symbol('g')
pred=phase(4*dr+g*z*z)
slopes=[s.solve(y-want,g)[0] for y,want in zip(pred,[908,-580,-Q(1545,14)])]
assert slopes==[-Q(436,9),2,2]
print('phase for angular slope g',pred,'implied slopes',slopes)
for label,f in [('printed input',4*dr),('companion slope',4*dr+2*z*z),('orbital',orbit),('recoil included',allterms)]:
    print(label,'flux',extract(f),'phase',phase(f))
assert phase(orbit)[0]==-Q(3065,4) and phase(allterms)==[-Q(64459,84),-Q(18055,36),-Q(21885,224)]
print('PASS')
