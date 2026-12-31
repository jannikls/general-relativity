if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

# numerator polynomials (in x) for the Bernstein/Arb certificate; symbols: x0,q2,K,c0,u0 ; c1=8/x0^2-2K x0 ; k=2/5
import sympy as sp, pickle, time
t0=time.time()
x,X0,q2,K,c0,u0=sp.symbols("x x0 q2 K c0 u0"); D=1-q2; T=D*x+2; y=x+2; k=sp.Rational(2,5)
c1=sp.Symbol("c1")
Fn=K*x**3+c1*x**2+c0*x+8          # F=Fn/x
pn=2*q2**2*x**3+q2**2*x-4*q2*x**3-7*q2*x**2+4*q2*x+4*q2+2*x**3+7*x**2+4*x-4
F=Fn/x; Sg=Fn/(x**2*y); dF=sp.diff(F,x)
ell=sp.diff(Fn,x)/Fn/2-(2/x+1/y)/2                      # (ln Sg)/2 derivative
n0=sp.diff(Fn,x)/Fn/4+1/y/4                              # N0=(xyF)^{1/4}=(y Fn)^{1/4}
S0=sp.together((sp.diff(n0,x)+n0**2-n0*ell)/Sg)
Z=(x-X0)/(x+X0); f=Z*(1+k*Z)
L=-sp.diff(sp.together((sp.diff(f,x,2)-sp.diff(f,x)*ell)/Sg),x)/2
g0=-f*sp.diff(pn/(y*T**2)/F,x)-f*sp.diff(S0,x)+L
A1=f*dF/F**2; g1=2*f*sp.diff(1/(T*F),x)
den=5*Fn**4*(x+X0)**5*T**4*y**3    # guess of a common positive denominator; checked below
def num(e,nm):
    n,d=sp.fraction(sp.cancel(sp.together(e))); 
    # normalise the sign: denominator must be positive for x>0
    print(nm,"den:",sp.factor(d),"deg",sp.Poly(n,x).degree(),"t=%.1f"%(time.time()-t0),flush=True)
    return sp.Poly(sp.expand(n),x),sp.factor(d)
import sys
which=sys.argv[1]
if which=="vm": e=-sp.Rational(3,2)*g1+g0
if which=="vp": e=4*A1+u0*g1+g0
if which=="w2p": e=g0-sp.Rational(3,4)*g1-q2*f*sp.diff(T*F,x)**2/(T**4*F**2*dF)
if which=="w2m": e=g0+sp.Rational(3,4)*g1-q2*f*sp.diff(T*F,x)**2/(T**4*F**2*dF)
P,d=num(e,which); pickle.dump((P,d),open("%s.pkl"%which,"wb"))

