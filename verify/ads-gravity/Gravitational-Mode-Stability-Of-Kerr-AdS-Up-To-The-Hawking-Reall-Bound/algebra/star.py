if not __debug__: raise SystemExit("Unoptimized Python required")
if not __debug__: raise RuntimeError("no optimization")
import sympy as S
from sympy import I,Matrix,diff,expand,factor
x,L=S.symbols('x L')
d=S.symbols('d:5');t=S.symbols('t:3')
D=sum(c*x**n for n,c in enumerate(d))
T=sum(c*x**n for n,c in enumerate(t))
def op(y,s):
    return expand(D*y.diff(x,2)+(2*T+(1+s)*D.diff(x))*y.diff(x)+((2*s+1)*T.diff(x)+S.Rational(3+s,2)*D.diff(x,2)-L)*y)
for s in [-2,2]:
    log=T/D+S.Rational(s,2)*D.diff(x)/D
    V=-(T+s*D.diff(x)/2)**2/D+2*s*T.diff(x)+3*D.diff(x,2)/2-L
    assert S.cancel(diff(D*log,x)+D*log**2+V-op(S.Integer(1),s))==0
y=S.Function('y')(x)
assert expand(diff(op(y,-2),x,4)-op(diff(y,x,4),2))==0
P=Matrix([[op(x**j,-2).coeff(x,i) for j in range(4)] for i in range(4)])
assert all(S.degree(op(x**j,-2),x)<=3 for j in range(4))
C=expand(P.det(method='berkowitz'))
def jets():
    a=[Matrix([[d[0],0]]),Matrix([[d[1]-t[0],d[0]]])]
    for n in range(4):
        v=sum((op(x**j,-2).coeff(x,n)*a[j] for j in range(n+2)),Matrix.zeros(1,2))
        a.append((-v/(d[0]*(n+2)*(n+1))).applyfunc(expand))
    return Matrix.vstack(24*d[0]*a[4],120*d[0]*a[5]+24*(d[1]+t[0])*a[4]).applyfunc(expand)
F=jets()
assert expand(F.det()-C)==0
assert (F.xreplace({z:-z for z in t})-F.adjugate()).applyfunc(expand).is_zero_matrix
print("Intertwining, opposite map = adjugate, determinant = cubic restriction OK")
a,h,M,w,m=S.symbols('a h M w m')
al=h*a*a;b=1-al;X=1+al
def sub(Y,U,l):
    return C.subs({**{v:expand(Y).coeff(x,i) for i,v in enumerate(d)},**{v:expand(U).coeff(x,i) for i,v in enumerate(t)},L:l})
Cr=sub((a*a+x*x)*(1-h*x*x)-2*M*x,I*((x*x+a*a)*w-a*X*m),L)
Ca=sub((1-x*x)*(1+al*x*x),a*w*(1-x*x)-X*m,-L)
assert expand(Cr-Ca-144*M**2*w**2)==0
print("C_radial - C_angular =",factor(Cr-Ca))
k=S.symbols("k",real=True)
fall=lambda z:z*(z-1)*(z-2)*(z-3)
assert expand((-2-2*I*k)*fall(2-2*I*k)+8*I*k*(k*k+1)*(4*k*k+1))==0
assert S.cancel((2+2*I*k)/fall(2+2*I*k)-I/(2*k*(4*k*k+1)))==0
print("both horizon fluxes OK")
b=1+a*a; X=1-a*a
lam=L-b; j=X*m-a*w
N=2*a*a*(lam-6)-8*(lam+1)*w*w+8*w**4+lam*(lam+2)-4*a*w*(5*j+2*a*w)
Z=4*(2*a*m*X+w*(2+lam-2*w*w))
E=4*a**4*(lam-6)**2+lam**2*(lam+2)**2+48*(lam+6)*a**3*w*j+8*lam*(5*lam+6)*j*w*a+4*a*a*(lam*(-12+(lam-4)*lam+24*j*j)+12*w*w*(2*lam+3*j*j))
assert expand(E-Ca.subs(h,-1))==0
J=F.subs(dict(zip(d+t,(1,0,b,-2*M,a*a,-I*w,0,I*a*j))))
assert expand(J[0,0]-N-12*I*M*w)==0
assert expand(J[1,1]-N+12*I*M*w)==0
assert expand(J[0,1]-I*Z)==0
assert expand(J.det()-E-144*M**2*w**2)==0
beta=S.Symbol("beta")
f0,f1=J*Matrix([1,I*beta])
assert expand(I*Z*(f1+I*beta*f0)-((Z*beta-N)**2-E))==0
print("infinity spin map, Dias-Santos quadratic, both branches OK")
# Direct substitution of Dias-Santos (3.12) with their frequency w/Xi.
o=S.Symbol('omega_DS')
D0=2*a**2*(lam-6)-8*(lam+1)*o**2*X**2+8*o**4*X**4+lam*(lam+2)-4*X**2*a*o*(5*(m-a*o)+2*a*o)
D1=4*a**4*(lam-6)**2+lam**2*(lam+2)**2+48*(lam+6)*a**3*X**2*o*(m-a*o)+8*lam*(5*lam+6)*(m-a*o)*X**2*a*o+4*a**2*(lam*(-12+(lam-4)*lam+24*(m-a*o)**2*X**2)+12*X**2*o**2*(2*lam+3*(m-a*o)**2*X**2))
D2=4*X*(2*a*m+o*(2+lam-2*o**2*X**2))
for given,derived in zip([D0,D1,D2],[N,E,Z]):
    assert S.cancel(given.subs(o,w/X)-derived)==0
print('Dias-Santos frequency and all three coefficients OK')
