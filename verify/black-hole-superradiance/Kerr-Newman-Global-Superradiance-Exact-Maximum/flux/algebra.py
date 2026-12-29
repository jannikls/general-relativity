if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Independent exact checks for the radial estimates."""
import sympy as sp
from math import factorial
from fractions import Fraction as F
__author__ = "Jannik Schilling"

def zero(eq):
    if sp.cancel(eq)!=0: raise ValueError(eq)

def check():
    x,b,a,m,s,S,u,w,mu,c,r,h=sp.symbols('x b a m s S u w mu c r h')
    D=r*r+a*a-2*r+c
    A=r*r+a*a
    K=a-A*x
    v=r*r*x*x-2*a*x+(a*x)**2-K*K/D
    z=a-(2*r-c)*x
    zero(v+(2*r-c)*x*x+z*z/D)
    zero(A*K-D*a*(1-a*x*s)-(2*r-c)*z+D*x*(r*r+2*r-c+a*a*(1-s)))
    B,L=sp.symbols('B L')
    f=1-2*x*B
    zero(-(f-2*x*u)**2/(u+2*B)**2+4*x*x*u/(u+2*B)-(4*x*u-f*f)/(u+2*B)**2)
    T=u/(u+2*B)
    zero(u*sp.diff(T,u)/2+T**2/4-T*(2-T)/4)
    zero((1-2*x)-(a-(1+a*a+b*b)*x)-b*b*x-(1-a)*(1-2*x)-x*(1-a)**2)
    zero((1-2*x)**2+4*x*((1-2*x)*(1-a)+x*(1-a)**2)-(1-2*x*a)**2)
    print("PASS scaled real potential, normalized current, Liouville term, charge envelope")
    N,P,Y,J,Z,G,dZ,dG,ddZ=sp.symbols('N P Y J Z G dZ dG ddZ')
    flow={N:2*P,P:Y-Z*N,Y:-2*Z*P+2*G*J,J:G*N,Z:dZ,G:dG,dZ:ddZ}
    def dot(X):return sum(sp.diff(X,k)*v for k,v in flow.items())
    forcing=-dZ*N+2*G*J
    zero(dot(dot(P))+4*Z*P-forcing)
    zero(dot(dot(P)**2+4*Z*P**2-2*forcing*P)-4*dZ*P**2+2*dot(forcing)*P)
    zero(dot(forcing)+ddZ*N+2*dZ*P-2*dG*J-2*G*G*N)
    t,k=sp.symbols('t k')
    flow.update({Y:-2*t*Y-2*Z*P+4*t*k*J,N:2*t*N+2*P,J:2*t*k*N})
    E=(Y+Z*N)/J
    zero(dot(E)-2*t*(-E+2*k+(2*Z-k*E)*N/J)-dZ*N/J)
    print("PASS energy quotient and initial sign differential identities")
    # Integral of the square of a constant-potential comparison solution.
    C=sp.cosh(k*h);H=sp.sinh(k*h)/k
    I=(w*w*(h+C*H)+2*w*Y*H**2+Y**2*(C*H-h)/k**2)/2
    if sp.simplify(sp.diff(I,h)-(C*w+H*Y)**2)!=0 or I.subs(h,0)!=0:raise ValueError(I)
    for n in range(9):
        if F(4**(n+1),2*factorial(2*n+3))!=F(4**n*6,3*factorial(2*n+3)):raise ValueError(n)
    if F(4**9,factorial(19))*F(100,99)>=F('3e-12'):raise ValueError('tail')
    print("PASS comparison integral and transfer remainder")

if __name__=='__main__':check()
