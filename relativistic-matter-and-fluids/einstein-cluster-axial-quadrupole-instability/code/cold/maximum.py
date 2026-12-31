"""Stationarity by elimination in squared, dimensionless growth.
Exact root isolation + complex ball quadrature along a real segment.
"""
import sympy as sy
from flint import ctx,arb,acb
def main():
    ctx.prec=640
    r=sy.Symbol('r')
    u=sy.Rational(1331,1536)*(r-1)**2/r**3
    d=2*u/(r-1)
    w=sy.cancel(u/(1-2*u))
    # det = z^2+P*z+Q. At stationarity z' = -D*z
    A=sy.cancel(d/u-6*u+2*d)
    B=sy.cancel(d/u-6*u-d*w/2)
    P,Q=map(sy.cancel,(4+A+B,A*B))
    D=sy.cancel((2*w-2)/r+w.diff(r)/w)
    # P' z + Q' - Dz (2z+P) = U z + V mod det
    U=sy.cancel(P.diff(r)+D*P)
    V=sy.cancel(Q.diff(r)+2*D*Q)
    elim=sy.cancel(V**2-P*U*V+Q*U**2)
    def roots(expr):
        poly=sy.Poly(sy.fraction(expr)[0],r)
        return [pair for pair,m in poly.intervals(eps=sy.Rational(1,10**85),inf=sy.Rational(1),sup=sy.Rational(5)) if pair[1]>1]
    def ball(iv):
        a,b=iv
        return arb(str(a)).union(arb(str(b)))
    def evalr(f,x):
        a,b=sy.fraction(f)
        def poly(t):
            y=arb(0)
            for c in sy.Poly(t,r).all_coeffs():y=y*x+arb(str(c))
            return y
        return poly(a)/poly(b)
    edges=list(map(ball,roots(Q)))
    assert len(edges)==2
    for t in edges: print('zero',t.str(65))
    print('stationarity candidates in (1,5]')
    pt=[]
    for iv in roots(elim):
        x=ball(iv)
        z=-evalr(V,x)/evalr(U,x)
        print(x.str(45),z.str(20))
        if z>0:pt.append(x)
        else: assert z<0
    assert len(pt)==1 and edges[0]<pt[0]<edges[1]
    x=pt[0]
    z=-evalr(V,x)/evalr(U,x)
    def func(t,analytic):
        m=1331*(t-1)**2/(1536*t*t)
        return m/(t*(t-2*m))
    # quadrature to midpoint + interval bound on unintegrated part
    mid=x.mid()
    part=acb.integral(func,5,mid)
    integ=part.real+(x-mid)*func(x,False)
    assert part.imag.contains(0)
    alpha=(1-2*evalr(u,arb(5))).sqrt()*integ.exp()
    rate=alpha*(z*evalr(w,x)).sqrt()/x
    # (log Lambda^2)'' from residual of stationary relation
    den=2*z+evalr(P,x)
    curvature=-(evalr(sy.cancel(U.diff(r)-U*D),x)*z+evalr(sy.cancel(V.diff(r)),x))/(z*den)
    print('rc',x.str(72),'alpha',alpha.str(72),'s',z.sqrt().str(72),'Lambda',rate.str(72),'log square curvature',curvature.str(22),sep='\n')
    assert curvature<0 and abs(rate-arb('0.0035804901391090749943785272535059957583'))<arb('1e-40')
    assert abs(x-arb('3.9522299456691015589056572896907027379599'))<arb('1e-40')
if __name__=='__main__':main()
