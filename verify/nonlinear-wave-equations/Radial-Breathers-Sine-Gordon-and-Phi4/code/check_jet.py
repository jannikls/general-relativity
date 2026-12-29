"""Finite algebra tests for the second variation."""
import sympy as s
def identities():
    def zero(z):
        if s.factor(z)!=0:raise ValueError(s.factor(z))
    v,c,l,h=s.symbols('v c ell h',positive=True)
    # Exact flat detuning to order sigma^2 in w. c is the first cosine.
    D=v*v+c*c
    dphi=4*c*v*(s.Rational(1,2)+v**2/6)/D
    phi=4*s.atan(c/v)
    ang=lambda u:(1-c*c)*u.diff(c,2)-c*u.diff(c)
    zero(dphi.diff(v,2)+ang(dphi)+(1-8*v*v*c*c/D**2)*dphi-ang(phi))
    # The reflected homogeneous solution and the Wronskian source at infinity.
    u=s.chebyshevt(3,c)
    B=c/4+u/8-s.chebyshevt(5,c)/8
    for sign in (-1,1):
        p=u+(sign*2*v*u/s.sqrt(8)+B)/D
        zero(p.diff(v,2)-sign*2*s.sqrt(8)*p.diff(v)+ang(p)+(9-8*v*v*c*c/D**2)*p)
    # v_physical = v + h*l*log(v). Expand the two derivative terms.
    a,b,x,y=s.symbols('Phi1 Phi2 chi1 chi2')
    q=1/(1+h*l/v)
    derivative=(q*q-1)*(b+h*y)+q*q.diff(v)*(a+h*x)
    radial=2*h*(1+h*v)*q*(a+h*x)
    source=s.series(radial-derivative,h,0,3).removeO().expand()
    first=2*a+2*l*b/v-l*a/v**2
    zero(source.coeff(h,1)-first)
    second=source.coeff(h,2)-v*first-2*x
    zero(second-(-l*a/v-2*l*b-3*l**2*b/v**2+3*l**2*a/v**3+2*l*y/v-l*x/v**2))
    # Bessel recurrence reduction before specialization.
    j0,j1,i=s.symbols('J0 J1 I')
    k=s.sqrt(8)
    j2=2*j1/k-j0
    j3=4*j2/k-j1
    j4=6*j3/k-j2
    zero(-8/k*(3*j1/2+j3/2+k*j2/2+k*j4/4-3*i/4)-(10*j0-2*k*j1+6*i/k))
    print('PASS detuning, reflected tests, second coordinate jet and Bessel reduction')
if __name__=='__main__':identities()
