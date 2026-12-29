"""Finite algebra underlying the continuum estimates and adversarial tests."""
from math import comb
from fractions import Fraction as F
import sympy as sp
from dirac import ctx,arb,endpoint,Unresolved,layer,jacobi
from certificate import mixing,arc

def identities():
    m,x,t,q,u,s,y,L,j=sp.symbols('m x t q u s y L j',positive=True)
    half=sp.Rational(1,2)
    p=1-x*x
    v=1+s*s
    w=m*s/v
    # Residue of Hintz (11), with r=1+u. Trace zero and no square root choice.
    K=m*s-((1+u)**2+s*s)*w
    a=sp.cancel(3*half-sp.I*(K/u-2*w*q*q*u/(1-q*q))).subs(u,0)
    d=-2*w*q+3*sp.I/(2*q)
    M=sp.Matrix([[a,d-sp.I*L],[d+sp.I*L,-a]])
    diff=-M.det()-(L**2-9/(4*q*q)+9*half**2-4*m*m*s**4/v**2)
    assert not sp.cancel(sp.expand(diff).subs(q**2,1-s**2))
    # Compare squared diagonal changes to the spherical (A=B=0) operator.
    A=m*(2-3*t)
    b2=4*(1-t)*(1-2*t)
    assert sp.expand(A*A-m*m*b2-m*m*t*t)==0
    for j0,sign in [(1,1),(2,-1)]:
        angular=3*half*x+m
        base=(angular**2-sign*(3*half+m*x))/p+9*half**2
        expected=((m+j0*x)**2-half**2)/p+j0*j0
        assert sp.cancel(base-expected)==0
        change=-2*angular*A+A*A*p-sign*A*x+6*m*(1-t)*x+m*m*b2*x*x-4*m*m*t*t
        assert sp.expand(change-(m*m*t*(5*t-6-t*x*x)+m*x*(6*t-2 if j0==1 else 2)))==0
    # Unit vector RN reduction in the ordered spin basis. Normalized link
    # equals the rank-one map between outgoing and incoming eigendirections.
    l=sp.symbols('l',positive=True)
    shift=2*m*m/(l+1)
    link2=4*m*m*(1-m*m/(l+1)**2)
    assert sp.cancel(shift*(2*l+2-shift)-link2)==0
    # Weight comparison on the interval t<=.12 by Bernstein coefficients.
    def positive(f,x,h):
        poly=sp.Poly(f,x)
        deg=poly.degree()
        for k in range(deg+1):
            assert sum(poly.nth(i)*h**i*comb(k,i)/comb(deg,i) for i in range(k+1))>0
    trial=sp.Rational(9,4)+t*(-24+sp.Rational(256,75))+20*t*t
    positive(sp.cancel((sp.Rational(9,4)-12*t-trial)/t),t,sp.Rational(3,25))
    positive(sp.Rational(25,4)-54*t+36*t*t-trial,t,sp.Rational(3,25))
    assert sp.cancel(sp.diff(b2,t)**2/(4*b2)-8-4/b2)==0
    assert (1-6*F(9,100)+4*F(9,100)**2)*16-4>2
    assert (1-6*F(3,25)+4*F(3,25)**2)*3>1
    assert -F(3,8)+F(1,4)+2*sp.sqrt(sp.Rational(9,320))<sp.Rational(22,100)
    assert -6+F(9,10)+6*F(22,100)+F(16,5)<0
    # Complete the full square without an asymptotic expansion.
    C,B=sp.symbols('C B')
    V=m*C*x+j/C+B*p
    residual=(m*x+j)**2/p-(m*t*x)**2+2*m*C*B*x-V**2/p+V.diff(x)-m*C
    target=-2*B*x-2*j*B/C-B**2*p+t*t*(m*m*x**4-j*j/C**2)/p
    assert sp.cancel(sp.cancel(residual-target).subs(t**2,1-C**2))==0
    ratio=(m*C)**2/(2*m*C)+m*m/(2*m*C)-m*m*(1-C*C)/(2*m*C+3)
    assert not sp.cancel(ratio-m*C-3*m*(1-C*C)/(2*C*(2*m*C+3)))
    f=(1-t)*(1-5*t)
    assert sp.cancel(f.subs(t,s*s/v)-(1-4*s*s)/v**2)==0
    critical=sp.Rational(1,5)
    assert f.subs(t,critical)==0 and f.diff(t).subs(t,critical)==-4
    h=(sp.sqrt(1-t*t)-sp.sqrt(b2)).subs(t,critical)
    assert h<0 and sp.simplify(h/4+(2*sp.sqrt(3)-sp.sqrt(6))/10)==0
    # Test equal l=m pair upper bounds in the three remaining intervals.
    for a0,b0,c0 in [(0,sp.sqrt(sp.Rational(3,2)),sp.Rational(8,5)),
                     (-sp.Rational(3,16),1,sp.Rational(7,4)),
                     (-sp.Rational(7,20),0,sp.Rational(19,10))]:
        for k in (2,3,4):
            Y=sp.sqrt((k-1)*(k+2))/(k+1)
            assert a0*k*k+k+half**2-k*c0/(k+1)-k*b0*Y<0
    # Column bound for the Legendre inverse.
    n=2+y
    U=n*(n-1)*(n+1)*(n+2)/((2*n+1)*(2*n+3))
    D=n*(n-1)*(n+2)*(n+1)/((2*n+1)*(2*n-1))
    for z in [0,1]:
        frac=sp.cancel((1+z)*n*(n+1)+2*(1-z)-z*(6*U+6*D/5)-1)
        for a1 in frac.as_numer_denom():assert min(sp.Poly(a1,y).all_coeffs())>=0
    assert U.subs(y,190)*2/(3*5**95)<sp.Rational(1,10**60)
    assert F(2*comb(223,2)*100,49*2**221)<F(1,10**60)
    # M_ext from M^4-Q^2 M^2-J^2=0. Implicit second differential.
    J,Q,Z=sp.symbols('J Q Z')
    g=Z**4-Q**2*Z**2-J**2
    def at(vv):return sp.cancel(vv.subs({Z:1,J:s}).subs(Q**2,1-s**2))
    H=sp.hessian(g,(J,Q,Z)).applyfunc(at)
    D=sp.Matrix([[1,0],[0,1],[s/v,Q/v]])
    hess=(-D.T*H*D/at(g.diff(Z))).applyfunc(lambda a:sp.cancel(sp.expand(a).subs(Q**2,1-s**2)))
    assert not sp.cancel(hess.det().subs(Q**2,1-s**2)-s*s*(s*s-3)/v**4)
    assert not sp.cancel(hess[0,1]+s*Q*(3-s*s)/v**3)
    print('PASS synchronous Frobenius residue, angular square, RN determinant, global inequalities, large-m completion, both tails and extremal Hessian')

def attacks(primary):
    ctx.prec=448
    assert endpoint(1,arb(3)/50,arb(11)/10)==0
    for flag in ['drop_sine','omit_cos']:
        assert endpoint(2,arb('.12'),0,control=flag)==0
    assert endpoint(2,arb('.12'),0)==1
    assert endpoint(2,arb('.11'),0)==0 and endpoint(2,arb('.11'),arb(1)/4)==1
    def reject(f):
        try:f()
        except Unresolved as exc:print('REJECT',exc)
        else:raise AssertionError('unsafe acceptance')
    t=primary[2,0,0][0]
    reject(lambda:endpoint(2,t,0,1))
    reject(lambda:endpoint(2,arb('.11484111594533'),0,3))
    reject(lambda:endpoint(2,t,0))
    reject(lambda:mixing(arb('0.94'),N=6))
    # A shift smaller than a printed 44-place unit must put both walls on
    # one side of the root. Also force a precision failure on adjacent walls.
    delta=arb('1e-48')
    assert [endpoint(2,t+v*delta,0) for v in [-1,1,2]]==[0,1,1]
    ctx.prec=90
    reject(lambda:endpoint(2,t+delta,0))
    ctx.prec=448
    assert arc(0)[3] < -5 and arc(128)[3]>0
    assert not (arc(0)[2]-2).overlaps(arc(0)[3])
    print('REJECT missing sine or cosine, mass/BF substitution, displaced bracket, wrong RN rotational count')
    # Fresh cache at larger precision to test the marginal all-m claim.
    ctx.prec=1024
    layer.cache_clear()
    jacobi.cache_clear()
    for m in (5,10,20,50,100,200):
        assert endpoint(m,arb(1)/5,-arb(m)/4,3*m+64)==1
    print('PASS 1024-bit t=1/5 tests m=5,10,20,50,100,200: exactly one D < -m/4 per m')
    print('CONTROL suppress interspin term: marginal O(m) coefficient flips sign from (2 sqrt(6)-4 sqrt(3))/5 to 2 sqrt(6)/5')
    ctx.prec=448
    layer.cache_clear()
    jacobi.cache_clear()
if __name__=='__main__':identities()
