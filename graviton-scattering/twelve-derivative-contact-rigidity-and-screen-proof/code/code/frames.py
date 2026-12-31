"""Commutators, real structure with momentum shifts, and jet countertests."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
from sympy import I,Matrix,diag,eye,zeros
from itertools import product
from random import Random
A=Matrix([[0,1],[1,0]]); B=Matrix([[0,-I],[I,0]]); C=diag(1,-1)
def comm(X,Y): return X*Y-Y*X
def iszero(X): return all(s.cancel(x)==0 for x in X)
z,w,a,c,b,d,r,f,h=s.symbols('z w a c b d r f h',nonzero=True)
def U(z,w): return diag(z/w,w/z)
def V(z,w,a,c,M): return U(z+a,w+c)*M*U(w,z)
swap={z:w,w:z,a:c,c:a,b:d,d:b,I:-I}
def bar(M): return M.xreplace(swap)
for S in (B,C):
    M=f*A+h*S
    X=V(z,w,a,c,M)
    real=iszero(A*bar(V(-z,-w,-a,-c,M))*A-X)
    assert real==(S==B)
    assert iszero(bar(X).T-V(z+a,w+c,-a,-c,M))
    R=diag(r**2,r**-2)
    assert iszero(V(r*z,w/r,r*a,c/r,M)-R*X*R.inv())
    assert iszero(V(z+b,w+d,a,c,M)*V(z,w,b,d,M)-V(z+a,w+c,b,d,M)*V(z,w,a,c,M))
    assert not iszero(V(z+b,w+d,a,c,M)-X)
    print('Pauli',2 if S==B else 3,'real',real,'Hermitian, SO(2), opposite frequencies pass; shift commutator nonzero')
g=s.symbols('g:8'); m=s.symbols('m:8')
def D(e): return s.cancel(sum(s.diff(e,t[i])*t[i+1] for t in (g,m) for i in range(7)))
def Euler(e,t):
    v=0
    for u in reversed(t[:4]): v=s.diff(e,u)-D(v)
    return s.factor(v)
G,g1,g2,g3=g[:4]
area=G*g3-g1*g2
assert s.expand(area-D(G*g2-g1**2))==0
for L,P,T in [(G*area/2,3*g1**3/4,G**2*g2/2-3*G*g1**2/4),
              (g2*area/2,-3*g1*g2**2/4,G*g2**2/4)]:
    assert not s.expand(L-P-D(T)) and Euler(P,g)!=0
    print('cubic representative',P,'Euler',Euler(P,g))
y=m[1]/g1; ar=G*D(y)-g1*y
assert s.cancel(ar-D(G*y-2*m[0]))==0
assert s.cancel(G**2*D(y)-2*g1*m[0]-D(G**2*y-2*G*m[0]))==0
for L,P,T in [(G*ar/2,3*g1*m[0]/2,G**2*y/2-3*G*m[0]/2),
              (y*ar/2,-3*g1*y**2/4,G*y**2/4)]:
    assert s.cancel(L-P-D(T))==0
    print('rational planar family',s.cancel(P),'Euler_m',Euler(P,m))
# Fourier Laurent polynomial, no quadrature.
t=s.Symbol('t')
wave=(t-1/t)/(2*I)+(t**2-1/t**2)/(4*I)
dx=lambda e:I*t*e.diff(t)
X=wave*A+dx(dx(wave))*B
L=lambda M:M.applyfunc(lambda e:s.expand(e).coeff(t,0)*2*s.pi)
second=L(comm(X,dx(X)))
third=L(comm(X,comm(X,dx(X)))/3)
assert second==zeros(2) and iszero(third-3*s.pi*(A+B))
print('loop integrals',second,third)
# A constant-direction rotation is an all-orders solution on the regular chart.
u,x=s.symbols('u x',real=True)
q=s.Function('q')(x)
E=s.cos(u*q)*eye(2)+I*s.sin(u*q)*A
assert iszero(E.diff(x)-I*u*q.diff(x)*A*E)
N=U(z,w)*A*U(w,z)
W=eye(2)+I*u*f*N
assert iszero(W*(eye(2)-I*u*f*N)-(1+u**2*f**2)*eye(2))
assert s.factor(W.det())==1+u**2*f**2
print('abelian transport exact; reflection det',s.factor(W.det()),'Gram det',s.factor(W.det()**2))
# Credible false positives for denominator tests.
assert not Euler(g1/G,g)
print('Euler(log derivative)=0, residue=1; no rational primitive')
rng=Random(1119); good=0
for _ in range(48):
    p=sum(rng.randint(-3,3)*rng.choice(g[:3])*rng.choice(m[:3]) for i in range(4))
    den=sum(rng.randint(-3,3)*rng.choice(g[:3])**2 for i in range(3))
    if not den or not s.denom(s.cancel(p/den)).free_symbols: continue
    assert s.denom(D(p/den)).free_symbols
    good+=1
print(good,'nonpolynomial rational inputs retain a denominator under D')
# A weak screen in a polynomial unimodular full frame with two extra readouts.
# Its first two rows alone have a moving determinant. Differentiated rows restore rank.
T=eye(2)+I*u*G*A
stack=T.col_join(T.applyfunc(D))
from itertools import combinations
minors=[stack[list(J),:].det() for J in combinations(range(4),2)]
assert s.gcd_list(minors)==1
assert iszero(T-G/g1*T.applyfunc(D)-eye(2))
print('screen minors',minors,'gcd one; W - g/g1 DW = I')
# Transverse differentiation does not commute even at top longitudinal order.
phi=s.Function('p')(x)
assert s.expand((x*phi).diff(x)-x*phi.diff(x))==phi
# A longitudinal gauge tilt creates a finite phase at fixed s.
assert s.simplify(s.exp(I*u**2*x*(f/u**2))-s.exp(I*f*x))==0
print('screen derivative commutator and surviving diffeomorphism phase verified')
