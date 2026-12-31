"""Independent field and response identities in SymPy."""
if not __debug__:
    raise RuntimeError("Proof checks require Python assertions. Remove -O and PYTHONOPTIMIZE.")
import sympy as S
from pathlib import Path
from itertools import product
def zero(*args):
    for v in args:
        t=S.cancel(S.together(v))
        assert not t,S.factor(t)
x,X,L,p,j=S.symbols('x X L p j')
D=x*x-1; H=X*X-1; r=x+X
def diff(F):
    return S.cancel(S.diff(F,x)+j*S.diff(F,p)+(L*p-2*x*j)/D*S.diff(F,j))
la=-1/D; sig=x/D-1/r; ps=-1/r**2; m=r**2/D
zero(diff(D*la),diff(D*sig)-H/r**2,diff(r*r*ps),
     (la**2+3*sig**2-3*H*m*ps**2)/2-2/D**2)
print('direct warps, Maxwell and radial Einstein background OK')
U=L*p-2*x*j
# Independent check in unrotated fields. Use dual amplitude derived from radial A derivative.
for i,(d,z,K,A) in enumerate([(-3*p,-D*sig*p,0,-D*j/L),
    (0,H*D*j/r,0,(X*x+1)*p-X*D*j/L),
    (U,-D*sig*U,2*j,(4*j-D*diff(U))/L)]):
    P=-diff(A)/m
    def lap(u,grad):return diff(D*diff(u))-L*u+2*D*diff(K)*grad
    zero(lap(d,la),lap(z,sig)-2*H*D*m*ps*(diff(P)-z*ps),
         diff(r*r*(diff(P)+2*(K-z)*ps))-L*m*P,
         L*A+r*r*diff(P)+2*(z-K),
         diff(K)+(la*d+3*sig*z-3*H*m*ps*P)/2,
         -2*diff(D*diff(K))/D-la*diff(d)-3*sig*diff(z)+3*H*m*ps*(diff(P)-z*ps),
         (L-2)*K-D*diff(diff(K))-4*x*diff(K))
    zero(S.cancel(3*z-d).subs({x:1,p:1,j:L/2}))
    print('warps + dual Bianchi + two-form + mixed, rr, angular, bolt',i,'OK')
ell=S.symbols('ell')
# Reconstruct leading source powers directly (j~ell p/x)
M=S.Matrix([[-3,0,ell*(ell-1)],[-X,H*ell,-X*ell*(ell-1)],[-1,X*ell,-ell*(ell-1)]])
zero(M.det()+4*ell**2*(ell-1))
print('unscaled determinant',S.factor(M.det()))
# Axial Euler-Lagrange variation and direct polynomial residual at infinity
r,b,s,w,v,W,V,a,c=S.symbols('r b s w v W V a c')
f=1-s/r; g=1-b/r
lag=3*L*s*b*(f**2*g*W**2+L*f*w*w/r**2+2*v*w/r**2)+r**2*g*V**2+L*v*v/f
def radial(F):return sum(S.diff(F,t)*u for t,u in zip([r,w,v,W,V],[1,W,V,a,c]))
zero((radial(S.diff(lag,W))-S.diff(lag,w))/(6*L*b*s)-radial(f**2*g*W)+(L*f*w+v)/r**2,
     (radial(S.diff(lag,V))-S.diff(lag,v))/2-radial(r**2*g*V)+L*v/f+3*L*s*b*w/r**2)
run=Path('logs/running.log').read_text()
z=S.symbols('z')
F=1-s*z; G=1-b*z
for l in range(2,6):
    k=l*(l+1)
    def col(h,j):
        # w=r^(l+1) h(z), v=r^l j(z). Retain original v. Clear denominators only.
        h=S.Integer(h);j=S.Integer(j)
        def E(y,a):return a*y-z*S.diff(y,z)
        for n in range(1,2*l+2):
            A=S.expand(E(F**2*G*E(h,l+1),l)-k*F*h-z*j).coeff(z,n)
            B=S.expand(F*E(G*E(j,l),l+1)-k*j-3*k*b*s*z*F*h).coeff(z,n)
            if n==2*l+1:return S.Matrix([A,B])/(2*l+1)
            h+=S.expand(A)*z**n/(n*(2*l+1-n))
            j+=S.expand(B)*z**n/(n*(2*l+1-n))
    M=S.Matrix.hstack(col(1,0),col(0,1))
    row=run.split('ell %d beta\n'%l)[1].splitlines()
    def parse(x):return S.sympify(x,locals={'s':s,'b':b})
    zero(*(M-S.Matrix([[parse(x) for x in line.split('|')] for line in row[:2]])),
          M.det()-parse(row[2][4:]),M[1,0]-3*k*s*b*M[0,1])
    for h in [-M[0,0],-M[1,1],M.det()]:assert all(x>0 for x in S.Poly(h,b,s).coeffs())
    print('all four coefficients, determinant and weighted signs OK',l,S.factor(M[0,0]))
# Use radial foliation constraints. x,D,P for mass, density and pressure.
x,D,P,i,A,J,B,K=S.symbols('x D P i A J B K')
u=x+P; h=1-2*x; alpha=u/h
def dot(y):
    return sum(S.diff(y,t)*a for t,a in [(x,D-x),(P,2*P-(D+P)*alpha),
        (D,2*D-i*(D+P)*alpha),(A,J),(J,B),(K,J+2*alpha*A)])
T=J+2*alpha*A
p1=h*(T-A)-2*K+h*((T-2*A)*alpha-J)+3*A
rho1=(4*K-6*h*(T-A)-2*(h*dot(T-A)+(dot(h)/2-h)*(T-2*A))+6*A)/2
F=(1+P-D)/h; V=(5*D+9*P+i*(D+P)-6)/h-4*alpha**2
rel=(u*J+(2+2*x+2*u*alpha-D-P)*A)/2
zero(p1.subs(K,rel)-(D+P)*A, dot(rel)-T-u*(B+F*J+V*A)/2,
     (rho1.subs(K,rel)-i*(D+P)*A).subs(B,-F*J-V*A))
Y=2*(1-x)/h
def residual(y):return h**2*(dot(y)+y*y+F*y+V)
v=dot(u)/u-1-dot(h)/(2*h)
gap=(D-P)*(5-8*x)+P*(16-36*x-4*P)+h*(D+P)*i
zero(residual(Y)-gap,residual(v)+3*(3*x-D)*h+16*P*(x-P/3)+13*(x-S.Rational(1,2))**2+
     S.Rational(25,3)*(P-S.Rational(3,10))**2, dot(u)+u*(alpha-2-dot(h)/(2*h))-(D-3*x))
bar=S.Rational(81,3712)*x**5/h**3
zero((h*S.diff(bar,x)).subs(x,S.Rational(4,9))-2,x*S.diff(bar,x)-(5-4*x)*bar/h)
print('4D Hamiltonian, rr, TOV reduction, Riccati identities and barrier saturation OK')
# Reconstruct cluster stresses from the same spatial constraints, verify radial conservation.
C=S.Rational(1,10); f=1-2*C*r*r
beta=-3*C/(1-2*C)
U=r**2*f*(1+beta*(1-r*r)+(18-24*C-2*beta)*(1-r*r)**2)
Q=U+S.integrate(S.cancel(2*C*r*U/f),(r,0,r))
for inside,out in [(U,r*(r-2*C)),(Q,r*r-2*C**2)]:
    zero(*[S.diff(inside-out,r,k).subs(r,1) for k in (0,1)])
dic={x:C*r*r,D:3*C*r*r,P:0,A:U,J:r*U.diff(r),B:r*S.diff(r*U.diff(r),r),K:Q}
# The cluster has identically zero radial pressure, so restore dot P = 0 in dot(T).
rho1=rho1-2*(D+P)*alpha*A
rho,pr=[S.cancel(t.subs(dic)/r**2) for t in (rho1,p1)]
pt=3*C*U
zero(r*S.diff(pr,r)+(rho+pr)*C*r*r/f-3*C*r*U.diff(r)+2*(pr-pt)-3*C**2*r**3*Q.diff(r)/f,
     pr.subs(r,1),S.limit(pr/U,r,0)-3*C,S.diff(pr-pt,r,2).subs(r,0),
     pr-(C*r*U.diff(r)+(2*C+2*C**2*r*r/f)*U-2*(Q-U)/r**2))
for y in [rho,pr,pt]:
    zero(y.subs(r,0))
    total=sum(abs(u) for u in S.Poly(y,r).all_coeffs())
    print('cluster component l1',total)
    assert total<2000
print('PASS')
