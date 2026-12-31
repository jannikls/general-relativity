if not __debug__: raise SystemExit("Verification requires assertions.")
"""Local algebraic falsification tests. The proof for all jets is in the accompanying paper."""
import sympy as sp
from sympy import I,Matrix,eye
def check(value,tag):
    seq=list(value) if isinstance(value,sp.MatrixBase) else [value]
    if any(sp.cancel(e)!=0 for e in seq):raise ValueError(tag)
    print(tag,'OK')
x,y,z,s,l=sp.symbols('x y z s l', real=True)
a,b,c,d,e,f=sp.symbols('a b c d e f', real=True)
# Independent harmonic data, each polarization up to tenth order.
for j in range(11):
    for pol in (1,I):
        # Direct solid harmonic coefficients with mode number two.
        sol=sum((-1)**k*2*sp.factorial(j)*z**(j-2*k)*(x*x+y*y)**k/
                (4**k*sp.factorial(k)*sp.factorial(k+2)*sp.factorial(j-2*k)) for k in range(j//2+1))
        phi=sp.expand(sp.re(pol*(x+I*y)**2)*sol)
        if sum(phi.diff(t,2) for t in (x,y,z)).expand()!=0:raise ValueError(j)
        axis=2*sp.hessian(phi,(x,y)).subs({x:0,y:0})
        if axis!=4*z**j*Matrix([[sp.re(pol),-sp.im(pol)],[-sp.im(pol),-sp.re(pol)]]):raise ValueError(j)
print('22 harmonic basis profiles and axis Hessians OK')
H=a+I*b
Hp=c+I*d
D=lambda t:sum(t.diff(m)*n for m,n in zip([a,b,c,d],[c,d,e,f]))
# A moving polynomial determinant compatible with every hypothesis and U=I.
B=Matrix([[0,H**2],[H.conjugate()**2,0]])
W=eye(2)+s**4*B
A=B.applyfunc(D)
check(W.det()-(1-s**8*(a*a+b*b)**2),'moving observation determinant')
check(W-B*A.inv()*(s**4*A)-eye(2),'ordered recovery from differentiated rows')
if all(sp.expand(q)==0 for q in A*B-B*A):raise ValueError('trivial commutator')
# An even, rational, weight-one candidate for beta, regular on generic signed lines.
q=a*a+b*b
beta=H**2*(q/D(q))**3
check(beta.xreplace({a:-a,b:-b,c:-c,d:-d})-beta,'quarter turn alone leaves even beta')
check(beta.xreplace({a:l**2*a,b:l**2*b,c:l**3*c,d:l**3*d})-l*beta,'jet weight one')
check(beta.xreplace({a:l*a,b:l*b,c:l*c,d:l*d})-l**2*beta,'signed degree two')
# At u=0, insert a uniform angular velocity into first and second derivatives.
rot={c:c-2*l*b,d:d+2*l*a,e:e-4*l*d-4*l*l*a,f:f+4*l*c-4*l*l*b}
check(D(beta).xreplace(rot)-D(beta)-4*I*l*beta,'charged derivative after rotation')
P=I*Matrix([[0,beta],[beta.conjugate(),0]])
T=P.applyfunc(D)
R=(P*T-T*P)/2
check(R[0,0]/I-(beta.conjugate()*D(beta)-beta*D(beta.conjugate()))/(2*I),'area sign')
check(R[0,0].xreplace(rot)/I-R[0,0]/I-4*l*q**2*(q/D(q))**6,'nonnegative rotating obstruction')
# Drop polynomial W, keep C=T_1=0. Scalar phase with arbitrary rational weight-one slope.
alpha=D(q)/q
check(sp.simplify(D(sp.exp(I*s*alpha))-sp.exp(I*s*alpha)*s*I*D(alpha)),'unbounded readout escape')
# A real two-component Fourier loop. Use residue calculus for its two moments.
t=sp.symbols('t')
wave=(t-t**(-1))/(2*I)+(t**2-t**(-2))/(4*I)
dx=lambda r:I*t*r.diff(t)
X=Matrix([[0,wave-I*dx(dx(wave))],[wave+I*dx(dx(wave)),0]])
Y=X.applyfunc(dx)
period=lambda M:M.applyfunc(lambda m:2*sp.pi*sp.residue(m/t,t,0))
check(period(X*Y-Y*X),'quadratic loop')
check(period((X*X*Y-2*X*Y*X+Y*X*X)/3)-3*sp.pi*Matrix([[0,1-I],[1+I,0]]),'cubic loop')
