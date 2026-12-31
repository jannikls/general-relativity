"""Schwarzschild vacuum perturbations. w is a growth rate, exp(w t)."""
import sympy as s
r,M,j,w,n,a,b,p,q=s.symbols('r M j w n a b p q')
F=1-2*M/r; Delta=r*r*F
D=lambda y:F*s.diff(y,r)
L=2*(r-3*M)/r**2
fact=lambda y:s.factor(s.cancel(y))
def ok(y):
    f=fact(y)
    assert f==0,f
def U(k,l):return F/r**2*(l*(l+1)-k*(k-1)+(4*k**2-6*k+2)*M/r)
# Transform radial Teukolsky R=Y/(r F^s). D is tortoise derivative
for k in (1,2):
    h=-F/r-k*s.diff(F,r)
    P=(k+1)*s.diff(Delta,r)/r**2-s.diff(F,r)
    K=s.I*w*r**2
    Q=F/r**2*((K**2-2*s.I*k*(r-M)*K)/Delta+4*s.I*k*s.I*w*r-(j-k)*(j+k+1))
    ok(P+2*h-k*L)
    ok(Q+P*h+h*h+D(h)+w*w+k*w*L+U(k,j))
    print('spin',k,'U=',fact(U(k,j)))
# Regge-Wheeler and Zerilli, including the two determinants
ell2=2*(n+1)
RW=F*(ell2/r**2-6*M/r**3)
ZE=2*F*(n*n*(n+1)*r**3+3*n*n*M*r*r+9*n*M*M*r+9*M**3)/(r**3*(n*r+3*M)**2)
d=3*M*F/(r*(n*r+3*M))
ok(ZE-RW-2*D(d))
U2=F/r**2*(ell2-2+6*M/r)
for V,g,sign in [(RW,L,1),(ZE,L-2*d,-1)]:
    C=fact(D(V)+g*V)
    ok(V+D(g)-U2)
    ok(C-sign*6*M*F**2/r**4)
    ok(D(C)+2*L*C)
    ok(C+D(U2)+(2*L-g)*U2)
    det=fact(V*U2-(2*w+g)*C)
    ok(det-4*F**2/r**4*(n*(n+1)-sign*3*M*w))
    print('odd' if sign==1 else 'even','map C',C,'det',det)
# Branch A. Highest degree in x=cos(theta) is 2j, j may be half integral
V=fact((U(2,2*j)-2*U(1,j))/2)
B=fact(U(1,j)-V)
ok(V-F/r**2*(j*j-1+3*M/r))
ok(B-F/r**2*(j+1-3*M/r))
C=fact(D(V)/V); E=fact((B+D(L))/V)
ok(E-(j-1+9*M/r)/(j*j-1+3*M/r))
comm=D(C)*p+C*B-D(E)*p*p-2*E*p*B-D(B)
print('A D+ p',B,' V',V,' commutation poly coefficients')
for i in [2,1,0]: print(i,fact(s.expand(comm).coeff(p,i)))
ok((D(C)-2*E*B).subs(j,1)-F/r**2*(-9+2*M/r))
ok(D(E)+3*M*F*(3*j+2)*(j-1)/(r**2*(j*j-1+3*M/r)**2))
p0=a-(j+1)/r+3*M/(2*r*r); q0=p0+b
ok(D(p0)-B)
Ares=fact(r**4*(p0*(q0+L)-V))
print('A last polynomial',Ares)
ok(Ares.subs(r,0)+3*M*M/4)
# Branch B and strict background null pair
ok(D(r*r/F**3)/(r*r/F**3)+6*M/r**2-2*F/r)
ok(D(r*r/F)/(r*r/F)-L)
ok(U(2,j)-D(L)-F/r**2*(j*(j+1)-6*M/r))
Bres=fact(r**4*(D(L)+(L+a)*(3*L+b)-U(2,j)))
ok(Bres.subs(r,0)-96*M*M)
print('B last polynomial',Bres)
l=fact(D(r/F)/(r/F))
strict=fact(r**4*(D(l)+(l+a)*(l+b)+F/r*(2*l+a+b)-F*j/r**2))
ok(strict.subs(r,0)-16*M*M)
print('strict null polynomial',strict)
# Indicial and separated radial check, independent of angular top degree.
for h in (0,-2):
    nu=(s.Integer(h)-1)/2
    print('gravity index',h,'Maxwell index',nu,'residual',nu*(nu+1))
    assert nu*(nu+1)!=0
# Polynomial numerator convention as defined here. y'/y is v.
v,l1,l2=s.symbols('v l1 l2')
def op(k,c,l):
    K=s.I*c*r*r
    return (k+1)*s.diff(Delta,r)/Delta, ((K*K-2*s.I*k*(r-M)*K)/Delta-4*k*c*r-l+k*(k+1))/Delta
P1,Q1=op(1,w/2,l1);P2,Q2=op(2,w,l2)
E=2*v*v+(4/r-2*P1+2*P2)*v+P2/r+Q2-2*Q1
Ed=s.diff(E,r)-s.diff(E,v)*(v*v+P1*v+Q1)
def res(sub):
    A,B=[s.expand(s.fraction(s.together(e.subs(sub)))[0]) for e in [E,Ed]]
    return s.Poly(s.resultant(A,B,v),r)
R=res({M:1})
print('separated resultant r degree',R.degree(),'lowest term',R.terms()[-1])
assert R.terms()[-1][1].is_nonzero and not R.terms()[-1][1].free_symbols
assert res({M:0,l1:2,l2:6}).is_zero
ok(P2.subs({w:0,l2:6})+r*Q2.subs({w:0,l2:6})-6*(r-M)/Delta)
print('flat resultant zero, static defect OK')
# Physical-space Teukolsky operator from the factored dyad equations.
t,mu,phi=s.symbols('time mu phi')
Y=s.Function('Y')(t,r,mu,phi)
T=lambda y:s.diff(y,t)
Z=s.sqrt(1-mu**2)
for k in (1,2):
    rho=-1/r; gamma=M/(2*r*r); muNP=-F/(2*r)
    beta=mu/(2*s.sqrt(2)*r*Z)
    delta=lambda f,sg:(-Z*s.diff(f,mu)+sg*s.I/Z*s.diff(f,phi))/(s.sqrt(2)*r)
    ang=lambda f: -s.diff((1-mu**2)*s.diff(f,mu),mu)-(s.diff(f,phi,phi)+2*s.I*k*mu*s.diff(f,phi)-k*k*f)/(1-mu**2)
    A=r*F**k; R=Y/A
    l=(T(R)-D(R))/2+(muNP-2*k*gamma)*R
    m=delta(R,-1)+2*k*beta*R
    eq=(T(l)+D(l))/F-(2*k+1)*rho*l-delta(m,1)+2*(k-1)*beta*m+3*(k-1)*M/r**3*R
    target=D(D(Y))-T(T(Y))+k*L*(D(Y)-T(Y))-F/r**2*(ang(Y)-k*(k-1)*Y+6*(k-1)*M/r*Y)
    ok(-2*F*A*eq-target)
    print('full angular and radial dyad equation spin',k,'OK')
ok(D(V)/V*B-D(B)+3*M*j*(j+1)*F**2/(r**3*(3*M+(j*j-1)*r)))
print('commutator constant term never zero outside for j>=1')
