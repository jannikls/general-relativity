"""Independent exact construction. Coefficients in Z[x,K,X,D,L,B,u]."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpz_mpoly_ctx
import sys
x,K,X,D,L,B,u=fmpz_mpoly_ctx.get(('x','K','X','D','L','B','u')).gens()
def dx(z): return z.derivative(0)
y=x+2; T=D*x+2; q=1-D; R=x+X
N=K*x**3+L*x**2+B*x+8
Fp=2*K*x**3+L*x**2-8
HX=2*K*x**2*X**2+8*x+8*X
assert (x-X)*HX-Fp*X**2==x**2*(8-2*K*X**3-L*X**2)
pn=2*D**2*x**3+7*D*x**2+(3-D)**2*x-4*D
# H=1/s_x^2=h/N; H'=h1/N^2, H''=h2/N^3
h=x*x*y; h1=dx(h)*N-h*dx(N); h2=dx(h1)*N-2*h1*dx(N)
m=dx(y*N)
# V0=v/(16*y*T^2*N^3)
v=16*pn*x*N**2+T**2*(x**2*(4*dx(m)*y*N-3*m**2)+2*h1*m)
dv=dx(v)*y*T*N-v*(T*N+2*y*D*N+3*y*T*dx(N))
def build(name,j,k,e):
    # f=(x-X)l/(k R^2), retain fraction-free derivatives
    l=(k+j)*x+(k-j)*X
    f=(x-X)*l
    a=dx(f)*R-2*f
    b=dx(a)*R-3*a
    c=dx(b)*R-4*b
    # common denominator 16*k*R^5*y^2*T^3*N^4
    g=-f*R**3*dv-4*y**2*T**3*N*(2*h*c*N**2+3*h1*b*R*N+h2*a*R**2)
    S=16*y**2*R**3
    A=f*S*T**3*N**2*Fp
    Jhalf=-f*S*T*N**2*(T*Fp+D*x*N)
    vm=g-3*Jhalf
    vp=g+4*A+2*u*Jhalf
    # For eta=1 the residual linear term after dropping the good slope
    # is -2q f D x/(T^2 N). Squared loss common to both endpoints.
    loss=q*l*S*X**2*D**2*x**2*N**4
    if e==1:
        polys=[HX*T*z-loss for z in [vm,vp]]
    else:
        # eta=1/e. Expand about w=-3/2. Test the unconstrained vertex
        # only when it can be outside the gap.
        r=( (e-1)*(2*u-3)-6 )*Fp*T**2-4*e*q*(T*Fp+D*x*N)
        rp=r+2*(2*u+3)*Fp*T**2
        W=16*e*q*HX*T*vm-X**2*S*l*N**2*r**2
        polys=[vm,vp,W,-r*rp]
    with open(name+'.dat','w') as out:
        print(len(polys),file=out)
        for P in polys:
            print(len(P),file=out)
            print(name,len(P),P.degrees(),max(abs(int(c)) for c in P.coeffs()))
            for I,C in P.terms(): print(*I,C,file=out)
build('base',2,5,1)
build('high',1,3,10)

