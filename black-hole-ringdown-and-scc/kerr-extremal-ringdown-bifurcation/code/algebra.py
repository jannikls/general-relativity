if not __debug__:raise RuntimeError('Assertions required')
import sympy as sp

def radial_operator(D, Dprime, K, r, w, lam):
    """Coefficients of R'', R', R in the starting radial equation."""
    i=sp.I
    return D,-Dprime,(K*K+4*i*(r-1)*K)/D-8*i*w*r-lam

def run():
    x,b,m,A,t,k,z,y=sp.symbols('x b m A t k z y')
    i=sp.I
    a=sp.sqrt(1-b**2)
    w=t/(2*i)
    d=2*b
    r=1-b+x
    D=x*(x-d)
    K=(r**2+a**2)*w-a*m
    lam=A+(a*w)**2-2*a*m*w
    f=2*D.diff(x)/D-i*K/D+t
    p=-3*d-2*i*(2*(1-b)*w-a*m)
    q=6-2*t-d*t
    u=4-lam-5*t*(1-b)+t*p
    H=1-q-d*t
    h=H/2+z
    B=k*(k+q-1)+u
    def check(v):assert sp.simplify(sp.cancel(v))==0
    a2,a1,a0=radial_operator(D,D.diff(x),K,r,w,lam)
    check(2*a2*f+a1-(p+q*x+t*x*x))
    check(a2*(f.diff(x)+f*f)+a1*f+a0-u-t*(1-2*t)*x)
    check(B.subs(k,h).subs({b:0,t:i*m})-(z*z+(7*m*m-9)/4-A))
    for s in (1,-1):
        j=h+int(s==1)
        g=2*s*z
        C=(j*y+s)*((p+d-d*j)*y-d*s)*(s+(j-2*t)*y)*t*y
        G=(h*(h+q-1)+u)*y*y-s*d*t*y
        check(G-(B.subs(k,h+s/y)*y*y-1-g*y))
        check((G*(1+y)*(1+(1+g)*y)-C).diff(y).subs(y,0))
    print('SymPy',sp.__version__,'gauge, indicial equation and tail cancellations checked')
