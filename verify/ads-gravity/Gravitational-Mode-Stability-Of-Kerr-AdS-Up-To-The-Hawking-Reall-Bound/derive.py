if not __debug__: raise SystemExit("Unoptimized Python required")
"""Re-derive the ODE coefficients and the polynomial inputs to the Arb bounds."""
__author__ = "Jannik Schilling"
import sys
from pathlib import Path
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("The exact prerequisites require assertions enabled")
base = Path(__file__).resolve().parent
sys.path.insert(0, str(base / "algebra"))
import sympy as s
from sympy import I, diff
import curvature, boundary, star, current, endchecks, spectral, barriers
import half as h
barriers.stationary()

def zero(expr):
    if s.cancel(s.together(expr)) != 0:
        raise ArithmeticError(str(expr))

# Gauge and both charts in the finite shooting calculation.
r,z,x,a,m,M,w,L,R,u,f = s.symbols('r z x a m M w L R u f', real=True)
b, Xi = 1+a*a, 1-a*a
D = (r*r+a*a)*(1+r*r)-2*M*r
K = (r*r+a*a)*w-a*m*Xi
j = m*Xi-a*w
logd = (D.diff(r)-I*K)/D
pot = -(I*K-D.diff(r))**2/D-4*I*K.diff(r)+3*D.diff(r,2)/2-L-b
Q = 3*D.diff(r)-2*I*K
V = 5*D.diff(r,2)/2-5*I*K.diff(r)-L-b
zero(D.diff(r)+2*D*logd-Q)
zero(diff(D*logd,r)+D*logd**2+pot-V)
Y = 1+b*z*z-2*M*z**3+a*a*z**4
k = w-a*j*z*z
inf = [Y, 3*Y.diff(z)+2*I*k, 5*Y.diff(z,2)/2+5*I*k.diff(z)-L-b]
for lhs,rhs in zip([z**4*D,12*z**3*D-z*z*Q,30*z*z*D-5*z*Q+V],inf):
    zero(lhs.subs(r,1/z)-rhs)
q,y=R**2,a*a/R**2
F=q+b*x*x-(q+b+y)*x**3+y*x**4
U=I*(R*w-a*j*x**2/R)
zero(F.subs(x,x+1)-((-3*q-b+y)*x+(-3*q-2*b+3*y)*x*x+(-q-b+3*y)*x**3+y*x**4))
for i,expr in enumerate([F,3*F.diff(x)+2*U,5*F.diff(x,2)/2+5*U.diff(x)-L-b]):
    zero(inf[i].subs({M:(q+a*a)*(1+q)/(2*R),z:x/R})*R**(2-i)-expr)
B=(1-u*u)*(1-a*a*u*u)
Ua=a*(f-a*m)*(1-u*u)-m*Xi
Va=(Ua-B.diff(u))**2/B+4*Ua.diff(u)-3*B.diff(u,2)/2-b
rem=a*a*(m*m+4-6*u*u)-2*a*f*(m+2*u)+a*a*(1-u*u)*(f+2*a*u)**2/(1-a*a*u*u)
zero(Va-Xi*((m-2*u)**2/(1-u*u)+2)-rem)
# The ell=2 Jacobi ground state in the spin -2 component has
# logarithmic derivative (m-2u)/(1-u^2). Compute its first moment.
for az in range(-2,3):
    wt=(1-u)**(2-az)*(1+u)**(2+az)
    zero((1-u*u)*wt.diff(u)-2*(az-2*u)*wt)
    zero(s.integrate((3*u-az)*wt,(u,-1,1)))
print("All five ell=2 ground-state angular moments verified")
print("Both radial matching charts and angular min-max perturbation verified")

# Shift at t uses the SAME eigenfunction in the angular quadratic form.
n,t,g,eta,e,A,k0,Y0,C,delta = s.symbols("n t g eta e A k0 Y C delta",real=True)
def pencil(v):
    return C+e*v+eta*v*v-(k0+A*(v-t))**2/Y0
v=t+delta+I*g
z0=pencil(v)
zero(s.re(z0)-delta/g*s.im(z0)-pencil(t)-(A*A/Y0-eta)*(delta**2+g**2))
zero(z0-pencil(t)-(delta+I*g)*(e+2*t*eta-2*k0*A/Y0+(eta-A*A/Y0)*(delta+I*g)))
# Compact equation obtained after clearing Y and using the selected power.
rho,theta,spin=s.symbols("rho theta spin")
zero((theta+rho-spin/2)**2-(rho-spin/2)**2-theta*(theta+2*rho-spin))
# Clearing the first two recurrences at positive-spin resonances.
d1,d2,c1,c2,c3=s.symbols("d1 d2 c1 c2 c3")
v0,v1,v2=d1*d2,-c1*d2,c1*c2-c3*d1
zero(d1*v1+c1*v0)
zero(d2*v2+c2*v1+c3*v0)
# Boundary stack, including the reciprocal slope.
p,bb,cc,dd,H=s.symbols("p bb cc dd H")
top=s.Matrix([[p,I*bb]])
lo=s.Matrix([[I*cc,dd]])
zero((top-H*lo).col_join(top+H*lo).det()-2*H*(p*dd+bb*cc))
print("Shift at the horizon, angular cancellation, both slope charts and cleared divisors verified")

# Generate exact, sparse polynomial terms. No spectral growth orders supplied.
# Y_0..4, T_0..2 are derivative jets, L is Lambda here.
G=h.G
den=s.expand(G.det())
zero(h.diff(den)-h.res[1])
zero(h.diff(h.Cstar))
jet=(h.L,*h.d,*h.t)
data=[]
def emit(name,p,syms):
    poly=s.Poly(s.cancel(p),*syms,domain=s.QQ)
    terms=poly.terms()
    data.append(f"{name} {len(syms)} {len(terms)}")
    for exps,coef in terms:
        data.append(" ".join(map(str,(*s.fraction(coef),*exps))))
for name,poly in [('d',den-h.L**2),('Cr',h.Cstar-h.L**4),
                  ('R',h.R-h.L**2*den),('S',h.S1),('alpha',h.res[0]),('beta',h.res[1])]:
    emit(name,poly,jet)
err=s.cancel((h.out[1,0]-h.Q*h.H.det())/h.Y)
dc=s.Symbol("dc")
gauge=(h.Y,h.Y1,dc,h.e,h.cp,h.ep,h.cpp,h.epp,h.alpha,h.beta,h.Q,h.Qp)
for name,poly in [('E',err),('J',h.H.det()-1),('Jp',h.dz(h.H.det()))]:
    emit(name,poly.subs(h.c,1+dc),gauge)
# Exact radial/angle Euler coefficients in powers of distance. The formal
# constant is removed via the indicial equation. The ordinary leading row
# determines a common radius for holomorphic continuation.
X=s.Symbol('X')
D0,D1,D2,D3,T0,T1,T2,r0,ell,S=s.symbols("D0 D1 D2 D3 T0 T1 T2 r0 ell S")
P=X*(D0+D1*X+D2*X**2+D3*X**3)
T=T0+T1*X+T2*X**2
E=s.expand((P/X)**2*(theta+r0)*(theta+r0-1)+(P/X)*P.diff(X)*(theta+r0)
    -(T+S*P.diff(X)/2)**2+P*(2*S*T.diff(X)+3*P.diff(X,2)/2-ell))
zero(E.coeff(X,0)-D0**2*(theta+r0)**2+(T0+S*D0/2)**2)
emit("endpoint",E-E.coeff(X,0),(D0,D1,D2,D3,T0,T1,T2,r0,ell,S,theta,X))
# Compact growth-current geometry, evaluated by Arb as well.
xx,yy,qq,uu=barriers.x,barriers.y,barriers.q,barriers.u
for name,expr in [('CW',spectral.compact_C),('WW',spectral.W),('VW',spectral.V)]:
    emit(name,expr*spectral.A**(4 if name=='VW' else 2),(xx,yy,qq,uu))
out=("\n".join(data)+"\n").encode()
if sys.argv[1:]==["--emit"]:
    sys.stdout.flush()
    (base/"coefficients.txt").write_bytes(out)
elif sys.argv[1:] or out!=(base/"coefficients.txt").read_bytes():
    raise RuntimeError("Coefficient inventory mismatch")
print("Exact generated coefficient stream",len(data),"rows",len(out),"bytes")

# Rung 2. Eliminate the cleared ingoing columns at the Schwarzschild base.
la,Dval,Hval=s.symbols('lambda Dval Hval')
A0=s.Matrix([[la-2*w*w,2*I*w],[6+2*I*w*(la+1-w*w),la+2-2*w*w]])
J0=star.J.subs({star.a:0,star.M:1,star.L:la+1,star.w:w})
v=A0.adjugate()*s.Matrix([Dval,Hval])
g0=la*(la+2)
zero(A0.det()-g0+12*I*w)
zero(s.Matrix.hstack(v,s.diag(1,-1)*J0*v).det()+
     2*A0.det()*Dval*(g0*Hval-6*(la+2-2*w*w)*Dval))
zero(star.fall(2+2*rho)-((2*rho-1)*4*rho)*(2+2*rho)*(1+2*rho)/2)
P=1+(1-x)**2-2*(1-x)**3
zero(P-4*x+5*x*x-2*x**3)
for j0,goal in enumerate([3,s.Rational(3,2),s.Rational(3,2)]):
    zero(s.integrate(6*x*(-s.log(x))**j0,(x,0,1))-goal)
print("Cleared horizon column and exact Dirichlet / Robin factorization, Jost moments OK")

# Regular Riccati root and analytic transport residual.
p,py,K,Kp,Y,Yp,Ypp,lam,spin,b1,b2,b1p,b2p=s.symbols("p py K Kp Y Yp Ypp lam spin b1 b2 b1p b2p")
H=I*p-spin*Yp/2
pot=K**2+I*spin*(K*Yp-2*Y*Kp)-spin**2*Yp**2/4+Y*(3*Ypp/2-lam)
E0=I*(py-2*spin*Kp+spin*Yp*lam/(p+K))+(3-spin)*Ypp/2
hh=H+Y*b1+Y**2*b2
err=Y*(I*py-spin*Ypp/2+Yp*b1+Y*b1p+2*Y*Yp*b2+Y**2*b2p)+hh**2+pot
dec=Y*(E0+(2*H+Yp)*b1)+Y**2*(b1p+b1**2+(2*(H+Y*b1)+2*Yp)*b2)+Y**3*(b2p+Y*b2**2)
zero((err-dec).subs(lam,(K*K-p*p)/Y))
zero((spectral.V-18*spectral.W*((spectral.q-spectral.W)/spectral.x**2+spectral.q*spectral.y*spectral.u**2)
      +spectral.compact_C**2+9*spectral.compact_C*spectral.W/spectral.x+spectral.y*spectral.W**2))
zero((spectral.q-spectral.W)/spectral.x**2+
     (1-spectral.q*spectral.y)/spectral.A-(1+spectral.y)*(1+spectral.q)*spectral.x/spectral.A**2)
print("Phase, cubic transport defect and regularized current polynomials OK")

# Equatorial limit, radial action, threshold substitution, and Liouville gauge.
sigma,zz,mu,mup,mupp,F,Fp,Fpp,V0=s.symbols("sigma zz mu mup mupp F Fp Fpp V0")
dd=1-a
ww=m*dd+sigma
ang=Va.subs(f,m+sigma)+b
a2=s.expand(ang).coeff(m,2)
zero(a2-dd**2-(Xi**2*u**2)/B)
zero(s.expand(ang).coeff(m,1).subs(u,0)+2*a*dd*sigma)
Yz=1+b*zz**2-2*M*zz**3+a*a*zz**4
kk=(1+a*a*zz**2)*ww-a*m*Xi*zz**2
bar=s.expand(Yz*(m*m*dd**2+m*(Xi-2*a*dd*sigma))-kk**2)
zero(bar.coeff(m,2)-zz**2*(Xi**2-2*M*dd**2*zz))
zero(bar.coeff(m,1).subs(zz,0)-Xi*(1-2*sigma))
l0=q*(1+a)**2/((q+a*a)*(1+q))
zero(1-l0-(q-a)**2/((q+a*a)*(1+q)))
zero(q*Yz.subs({zz:x/R,M:(q+a*a)*(1+q)/(2*R)})-
     (1-x)*(q*(1+x+x*x)+(b-y*x)*x*x))
zero(s.diff(l0*(1-t*t)/R,t)+2*l0*t/R)
# d/dtau(mu F')=mu V0 F
zero(mu**s.Rational(1,2)*(V0*F-mup*Fp/mu)+mup*Fp/s.sqrt(mu)+
     (mupp/(2*s.sqrt(mu))-mup**2/(4*mu**s.Rational(3,2)))*F-
     (V0+mupp/(2*mu)-mup**2/(4*mu**2))*s.sqrt(mu)*F)
print("Polar oscillator, radial oscillator, action, regularization and Liouville identity OK")
