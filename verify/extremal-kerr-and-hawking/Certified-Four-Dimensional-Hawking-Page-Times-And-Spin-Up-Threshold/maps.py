"""Exact radial intertwiners, first variations and comparison identities."""
import sys
if sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O/-OO)")
sys.dont_write_bytecode=True
__author__ = "Jannik Schilling"
import sympy as sp

r,z,v,L,w,u,k = sp.symbols("r z v L w u k", real=True)
D=r*(r-2)
F=1-2/r
I=sp.I
def check(x):
    y=sp.cancel(x)
    if y!=0:
        raise ArithmeticError(str(sp.factor(y))[:500])
def first(f):
    numer=sp.together(f).as_numer_denom()[0]
    check(numer.subs(v,0))
    check(numer.diff(v).subs(v,0))

def rw(h):
    # z=iw, v=i am. Drop quadratic terms after substituting the equations.
    yp=((1+h)*D.diff(r)-2*z*r**2+2*v)/D
    yq=(-(4*h+2)*z*r-L+h*(h+1)-2*v*z*(1+h*h/L))/D
    fp=(F.diff(r)-2*z+2*v/r**2)/F
    fq=(-2*z*v/r**2-2*v/r**3-L/r**2-2*(1-h*h)/r**3-(24*v*(3*r-7)/(L*z*r**6) if h==2 else 0))/F
    if h==0:
        A,B=r,sp.S.Zero
    elif h==1:
        A=r**3-r**2/(2*z)+v*(-1/(L*z)+(1-L)*r/(L*z)-r*r/L)
        B=(r-2)*(-r*r/(2*z)+v*r/(2*L*z))
    else:
        A=r**5+r**4/(2*z)+(L-16*z-4)*r**3/(4*z*z)+(6-L)*r*r/(2*z*z)
        A+=v*(12/(L*z**3*r)-(8*z+6)/(L*z**3)+(3*L-6)*r/(L*z*z)
              +(-L*z+8*z+3)*r*r/(L*z*z)+(4-3*L)*r**3/(2*L*z)-4*r**4/L)
        B=(r-2)*(-r**4/(2*z)-r**3/(2*z*z)+3*r*r/(2*z*z)
              +v*(6/(L*z**3*r)-3/(L*z**3)-4*r/(L*z*z)+(L+2)*r*r/(2*L*z*z)+2*r**3/(L*z)))
    E=A.diff(r)-B*yq
    G=A+B.diff(r)-B*yp
    first(E.diff(r)-G*yq+fp*E+fq*A)
    first(G.diff(r)+E-G*yp+fp*G+fq*B)
    check(B.subs(r,2))
    check(sp.limit(A/r**(2*h+1),r,sp.oo)-1)
    check(sp.limit(B/r**(2*h+2),r,sp.oo))
    H=A.subs({r:2,z:I*w,v:I*u})
    k0=4*w-u
    normal=[k0/w,k0*(4+4*k0**2)/(4*w**3),k0*(4+k0**2)*(4+4*k0**2)/(4*w**5)]
    err=k0/(4*w)*H*sp.conjugate(H)-normal[h]
    check(err.subs(u,0))
    check(err.diff(u).subs(u,0))
    print("PASS spin",h,"RW operator through first order, both flux factors",flush=True)

def dirac():
    # R=outgoing spinor component, W=lambda sqrt(F)/r, k=w-u/r^2.
    K=r*r*w-u
    p=K/r**2
    dlog=(3-r)/r**2
    check(D.diff(r)/(2*r*r)-F.diff(r)+dlog)
    check((r-1)*K/r**4-2*w*F/r+F*p.diff(r)-p*dlog)
    y=sp.Symbol("y")
    V=k*(1-y*y)**2/4*(k*y*y+y*(1-3*y*y)/2)
    check(V.diff(y)*8-k*(1-y*y)*(1+4*k*y-14*y*y-12*k*y**3+21*y**4))
    print("PASS spin 1/2 Dirac pair and unimodality polynomial",flush=True)

def scalar():
    a,m=sp.symbols("a m")
    U=r*r+a*a
    delta=U-2*r
    B=delta/U
    g=r*delta/U**2
    check(B*sp.diff(sp.sqrt(U),r)-g*sp.sqrt(U))
    check(g*g+B*g.diff(r)-delta*((delta+r*delta.diff(r))*U-3*r*r*delta)/U**4)
    check(sp.expand(((delta+r*delta.diff(r))*U-3*r*r*delta))-(2*r**3+a*a*r*r-4*a*a*r+a**4))
    for j in (0,1,2,4):
        h=sp.Rational(j,2)
        N=[k/w,1,w/k,0,4*w**3/(k*(4+4*k*k))][j]
        rho2=sp.prod(((h-i)*2)**2+4*k*k for i in range(j))/(2*w)**(2*j)
        target=[k/w,(1+4*k*k)/(4*w*w),k*(4+4*k*k)/(4*w**3),0,k*(4+k*k)*(4+4*k*k)/(4*w**5)][j]
        check(N*rho2-target)
    print("PASS Kerr KK potential and four negative-spin normalizations")

if __name__=="__main__":
    for spin in (0,1,2):
        rw(spin)
    dirac()
    scalar()
