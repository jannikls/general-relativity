if not __debug__: raise SystemExit("Unoptimized Python required")
"""Additional exact identities and analytic majorant data."""
import sympy as s
import half as f
import star
from sympy import I,Matrix as Mat
def check(e):
    if s.cancel(s.together(s.expand(e)))!=0: raise ValueError(e)
# Algebraic budgets on |Y^(j)|<=D, |T^(j)|<=D^5 N, |L|<=2N^2.
D,N=s.symbols('D N',positive=True)
def budget(poly,wt):
    P=f.poly(poly)
    norm=0
    for powers,c in P.terms():
        l,*jets=powers
        times=sum(jets[5:])
        if 2*l+times>wt or sum(jets[:5])+5*times>79:raise ValueError(powers)
        norm+=abs(c)*2**l
    if norm>2**16:raise ValueError(norm)
    return norm
for p,wt in [(f.den-f.L**2,3),(f.Cstar-f.L**4,6),(f.R-f.L**2*f.den,7),(f.S1,5),(f.res[0],4),(f.res[1],3)]:
    print('D^80 coefficient budget, weight',wt,'norm',budget(p,wt))
check(f.diff(f.Cstar))
check(f.diff(f.den)-f.res[1])
# The initial half transformation has determinant det G.
check((f.J.inv()*f.G*Mat([[f.Y,0],[f.Y1-f.T,1]])).det()-f.den)
# Coefficient of the transformed equation in divergence form.
check(f.out[1,1]-f.Y*(f.dz(f.H.det())+f.beta*f.H.det()))
# Full two-row gauge remainder is a polynomial after removing Y.
err=s.cancel((f.out[1,0]-f.Q*f.H.det())/f.Y)
syms=(f.Y,f.Y1,f.c,f.e,f.cp,f.ep,f.cpp,f.epp,f.alpha,f.beta,f.Q,f.Qp)
small=s.Symbol('small')
poly=s.Poly(err.subs(f.c,1+small),*syms,small,domain=s.QQ)
norm=0
for powers,c in poly.terms():
    nd=sum(i*j for i,j in zip(powers,[0,0,0,-3,-1,-3,-1,-3,-1,-1,2,2,-1]))
    dd=sum(i*j for i,j in zip(powers,[1,1,0,100,100,100,100,100,100,100,100,100,100]))
    if nd>-1 or dd>690:raise ValueError(powers)
    norm+=abs(c)
if norm>=2**16:raise ValueError(norm)
print('Gauge remainder <= D^691/N, norm',norm)
# Real-frequency Wronskians at the two ends.
r,t,w,ell,M,a,m,g=s.symbols('rho t w ell M a m g',real=True)
p,d,pb,db=s.symbols('p d pb db')
J=star.J.subs(dict(zip([star.a,star.w,star.m,star.M,star.L],[a,w,m,M,ell])))
def W(x,y):return x[0]*y[1]-x[1]*y[0]
check(W(J.conjugate()*Mat([pb,db]),[p,d])+W(J*Mat([pb,-db]),[p,-d])+24*I*M*w*W([pb,-db],[p,d]))
check(J[1,0]+J[1,0].conjugate())
fall=star.fall
check((-2+2*r)/(2+2*r)/fall(2-2*r)**2-1/((2+2*r)*(-2+2*r)*(2*r)**2*(4*r**2-1)**2))
# Starobinsky angular adjoint: powers of endpoint terms y_-^(j) y_+^(3-j).
for mu in range(-12,13):
    d0=1-mu/s.Integer(2)+s.Rational(abs(mu-2),2)
    d1=1+mu/s.Integer(2)+s.Rational(abs(mu+2),2)
    if min(d0,d1)<0 or d0+d1<4:raise ValueError(mu)
v=s.Symbol('v',nonnegative=True)
for sign in [1,-1]:
    mu=sign*(v+2)
    check(2+(sign*(mu-2)+sign*(mu+2))/2-(4+v))
# X_- and X_+ at a=0, M=R=1. Difference Dirichlet and average Robin.
l=s.Symbol('lambda',real=True)
S=Mat([[l-2*w*w,2*I*w],[2*I*w*(l+1-w*w),l+2-2*w*w]])
check(S.det()-l*(l+2))
check((l+2-2*w*w)*(S*Mat([p,d]))[0]-2*I*w*(S*Mat([p,d]))[1]-l*(l+2)*p)
u=s.Symbol('u')
b=1-u*u
j=(m-2*u)/b
check((m-2*u)**2/b+3-s.diff(b*j,u)-b*j*j-5)
print('Schwarzschild base, conserved pair and horizon ratio OK')
# Horizon shift energy. The imaginary multiplier has no division by k_h.
n,h,eta,e,Y,A,k0,G,L,sigma=s.symbols('n h eta e Y A k0 gamma L sigma',real=True)
delta=n-h
k=k0+A*(delta+I*G)
V=L+I*G*(2*eta*n+e)-k*k/Y
check(s.re(V)-delta*s.im(V)/G-(L-eta*n*n+eta*h*h-delta*e+
    (delta**2*(A*A-eta*Y)+G**2*A*A-k0*k0)/Y))
check(L-eta*n*n-(sigma*L+(1-sigma)*(L-eta*n*n)-sigma*eta*n*n))
check(2*(delta**2+h**2)-n**2-(delta-h)**2)
x=s.Symbol('x')
check((1-x)+2*x*x-s.Rational(1,2)-2*(x-s.Rational(1,4))**2-s.Rational(3,8))
# Direct Riccati defects for two weighted corrections, with no Taylor remainder.
H,Hp,Yp,b1,b1p,b2,b2p=s.symbols('H Hp Yp b1 b1p b2 b2p')
h1=H+Y*b1
h2=h1+Y**2*b2
res=Y*(Hp+Yp*b1+Y*b1p+2*Y*Yp*b2+Y**2*b2p)+h2*h2-H**2
check(res-Y*(Hp+(2*H+Yp)*b1)-Y**2*(b1p+b1*b1+(2*h1+2*Yp)*b2)-Y**3*(b2p+Y*b2*b2))
# Frobenius recurrence majorant for j>2, clearing the first two denominators.
i=s.Symbol('i',positive=True)
check((i+3)*(i+1)-(i+3)**2/3-2*i*(i+3)/3)
check(3*s.Symbol('C')/(1+6*s.Symbol('C')-1)-s.Rational(1,2))
print('Horizon-shift energy, weighted Riccati defects, Frobenius comparisons OK')
# Direct coefficient norms for all radii. x,y in [0,1], q<=B^2.
import barriers as b0
x,y,q,u=b0.x,b0.y,b0.q,b0.u
A=1+y*x*x
W=(A*(x*x+q)-(1+y)*(1+q)*x**3)/A**2
C=-2*x*(1-y*q)/A+(1+y)*(1+q)*x*x*(3-y*x*x)/A**2
compact_C=C
Jc=C+4*W/x
V=18*(q/x**2+q*y*u**2)*W-Jc**2-Jc*W/x-(y-2/x**2)*W**2
for expr in [C*A**2,W*A**2,V*A**4]:
    P=s.Poly(s.cancel(expr),x,y,q,u)
    if P.degree(q)>2 or sum(map(abs,P.coeffs()))>2**16:raise ValueError(P)
print('Compact coefficient norms all radii <= B^5')
# Check the conjugate Wronskian factor and the sign argument.
aa,bb,Ca=s.symbols('aa bb Ca',real=True)
Pfac=(2+2*r)*(-2+2*r)*(2*r)**2*(4*r**2-1)**2
check(Pfac.subs(r,-I*t)-16*t*t*(1+t*t)*(1+4*t*t)**2)
check(fall(2+2*r)*fall(2-2*r)-Pfac)
check(aa**2+(Ca+144*M*M*w*w)*bb**2-24*M*w*aa*bb-(aa-12*M*w*bb)**2-Ca*bb**2)
# Angular adjoint concomitant (real coefficients).
a0=s.Function('a0')(x)
b1=s.Function('b1')(x)
con=sum((-1)**i*a0.diff(x,i)*b1.diff(x,3-i) for i in range(4))
check(s.diff(con,x)-a0*b1.diff(x,4)+a0.diff(x,4)*b1)
# Angular and radial indicial equations.
for mu0 in [-1,1]:
    for spin in (-2,2):
        X=1-a*a
        B0=(1-u*u)*(1-a*a*u*u)
        U=a*w*(1-u*u)-X*m
        check((U+spin*s.diff(B0,u)/2).subs(u,mu0)**2-X**2*(m+mu0*spin)**2)
        check(s.diff(B0,u).subs(u,mu0)**2-4*X**2)
# Determinant at infinity and base-point signed energy for complex w.
check(J.det()-star.Cr.subs({star.h:-1,star.L:ell,star.a:a,star.M:M,star.w:w,star.m:m}))
Z=n+I*G
check(s.re(Z**2)-n/G*s.im(Z**2)+n**2+G**2)
C=s.Symbol('C',real=True)
check(s.re((l+2-2*Z**2))-n/G*s.im(l+2-2*Z**2)-(l+2+2*(n*n+G*G)))
print('Angular adjoint, indicial equations and real-axis square OK')
