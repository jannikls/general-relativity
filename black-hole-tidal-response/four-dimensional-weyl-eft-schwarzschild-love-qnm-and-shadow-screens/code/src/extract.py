"""Recover the normalizations and potentials without entering either as input.
Run beside variation.py. Uses the same field-equation implementation.
The potential table in operators.py is consulted only after extraction."""
import variation as v
import sympy as s
def extract(h,H,j):
    r,tau,eps,l=v.r,v.tau,v.eps,v.ell
    u=l*(l+1)-2
    f0=1-2/r
    f=v.const(f0)
    N=v.const(1)
    if j==0:
        f+=eps*(216/r**6-392/r**7)
        N-=eps*(108/r**6)
    if j==1:
        f+=eps*(4608/r**9-8576/r**10)
        N-=eps*(1792/r**9)
    h=[v.const(y)+eps*z for y,z in zip(h,H)]
    if v.even:
        psi=(2*r/(u+6/r))*(h[3]-f*h[1]*(1/(tau*r)))
    else:
        psi=(2*r/u)*(h[0].d(1)-tau*h[1]-h[0]*(2/r))
    K=f*N*(f*N*psi.d(1)).d(1)-tau**2*psi
    phi=psi.part(0,0)
    dphi=psi.d(1).part(0,0)
    V0=K.part(0,0)/phi/f0
    R=(K-f*V0*psi).part(1,0)
    jac=phi.der(3)*dphi.der(4)-phi.der(4)*dphi.der(3)
    assert jac
    a=(R.der(3)*dphi.der(4)-R.der(4)*dphi.der(3))/jac
    b=(phi.der(3)*R.der(4)-phi.der(4)*R.der(3))/jac
    assert not (R-a*phi-b*dphi)
    Ap=-b/(2*f0**2)
    dV=(a+f0*(f0*Ap).der(0))/f0
    from operators import data,r as rr,w
    t,y,A,B=s.symbols('t y A B')
    def conv(q):
        def pol(h):
            return sum(s.Rational(str(c))*s.prod(i**k for i,k in zip([rr,t,y,A,B],p)) for p,c in h.terms())
        return s.factor(pol(q.n)/pol(q.d))
    ap=conv(Ap)
    assert ap.free_symbols <= {rr}
    norm=s.integrate(ap,rr,risch=True)
    assert not norm.has(s.Integral)
    norm=s.factor(norm-s.limit(norm,rr,s.oo))
    assert s.cancel(s.diff(norm,rr)-ap)==0
    _,_,_,Vbase,pred=data(l,v.even,j)
    got=s.cancel(conv(dV).subs(t,-s.I*w))
    assert s.cancel(got-pred)==0 and s.cancel(conv(V0)-Vbase)==0
    print('extracted A1',norm,'extracted V1',s.factor(got))
    if not v.even and j==1:
        wrong=1152*(-167/(9*rr**9)+9/rr**8)
        print('A1 recovered minus printed',s.factor(norm-wrong))
        assert s.cancel(norm-wrong-1280/rr**9)==0
    if v.even and j==1:
        assert s.cancel(got.subs(w,0)+pred.subs(w,0))!=0
if __name__=='__main__':
    v.master=extract
    for l in [2,3]:
        for e in [False,True]:v.run(l,e)

