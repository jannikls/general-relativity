"""Static Green identity in fixed areal r, M=1."""
from operators import *
def one(l,e,j):
    f,df,dn,V,dV=data(l,e,j)
    k,W=dar(l)
    Y=r**3 if l==2 else r**4-s.Rational(5,3)*r**3
    if e:Y=s.cancel((f*s.diff(Y,r)+W*Y)/k)
    assert s.cancel(s.diff(f*s.diff(Y,r),r)-V*Y)==0
    H=s.diff((df+f*dn)*s.diff(Y,r),r)-(dV.subs(w,0)-dn*V)*Y
    B=s.factor(Y*H)
    scale=s.Rational(l*(l-1),2*(l+1)*(l+2)*(2*l+1))
    if (l,j)==(3,0):
        result=scale*s.series(B,r,s.oo,2).removeO().expand().coeff(r,-1)
        return 'log(r/M)',result
    F=s.integrate(s.cancel(B),r,risch=True)
    assert s.cancel(s.diff(F,r)-B)==0 and not F.has(s.Integral)
    raw=scale*(s.limit(F,r,s.oo)-F.subs(r,2))
    t=s.symbols('t')
    edge=s.limit(720*(t*(t+1)-6)/(4-2*t),t,2) if (l,e,j)==(2,1,0) else 0
    return 'constant',s.cancel(raw+scale*edge),raw,scale*edge
if __name__=='__main__':
    expected=[[-20,-s.Rational(432,25),s.Rational(96,5)],[28,s.Rational(1008,25),0],
              [s.Rational(4800,7),-s.Rational(6672,7),s.Rational(4128,7)],[-960,1584,0]]
    for l in [2,3]:
        for e in [0,1]:
            for j in [0,1,2]:
                a=one(l,e,j)
                print(l,'EB'[1-e],['c3','c4','ct4'][j],a,flush=True)
                assert a[1]==expected[2*l-4+e][j]

