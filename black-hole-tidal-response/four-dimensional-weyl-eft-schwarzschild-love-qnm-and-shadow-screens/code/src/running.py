"""Finite running example and independent tests of printed formulae in 2606.07070v3."""
from operators import *
for e in [0,1]:
    f,df,dn,V,dV=data(3,e,0)
    k,W=dar(3)
    Y=r**4-s.Rational(5,3)*r**3
    if e:Y=s.cancel((f*s.diff(Y,r)+W*Y)/k)
    B=s.cancel(Y*(s.diff((df+f*dn)*s.diff(Y,r),r)-(dV.subs(w,0)-dn*V)*Y))
    F=s.integrate(B,r,risch=True)
    assert s.cancel(s.diff(F,r)-B)==0 and not F.has(s.Integral)
    # Write H=deltaY/Y. H'=-int_2^r B / (f Y^2), H(infty)=0.
    # Through r^-7 only need r^2,r,log r,const in the numerator.
    Z=s.series(F-F.subs(r,2),r,s.oo,1).removeO().expand()
    z=s.Symbol('z',positive=True)
    D=s.series((Z/(r**-8*f*Y**2)).subs(r,1/z)*z**6,z,0,7).removeO()
    H=s.integrate(D,(z,0,z))
    coeff=s.series(H*(z**4*Y.subs(r,1/z)),z,0,8).removeO().expand().coeff(z,7)
    a=s.Symbol('L')
    ans=s.expand_log(coeff,force=True).subs(s.log(z),-a-s.log(2))*s.Rational(3,20)
    ans=s.simplify(ans)
    print('cubic l3','polar' if e else 'axial','raw rescaled master response, L=log(r/2M)',ans)
    assert s.diff(ans,a)==(-960 if e else s.Rational(4800,7))
    assert ans.subs(a,0)==(s.Rational(944406,875) if e else -s.Rational(31236,49))
f,df,dn,V,dV=data(2,1,1)
z=2/r
Y=(4+6*z-3*z**3)/z**3/(4+3*z)
Z=-z**2/100/(4+3*z)**2*(-24192-44352*z-44496*z**2+37674*z**3+38428*z**4-43350*z**5-27900*z**6+12300*z**7+2025*z**8)
def residual(Y1,static_sign):
    return s.factor(s.diff(f*s.diff(Y1,r)+(df+f*dn)*s.diff(Y,r),r)-V*Y1-(static_sign*dV.subs(w,0)-dn*V)*Y)
for pow in [2,5]:
    for mult in [1,-1]:
        res=residual(Z*z**(pow-2),mult)
        print('Eq 5.58 power',pow,'static 128 sign',-mult,'residual at r=3M',res.subs(r,3))
        assert (res==0)==(pow==2 and mult==1)
        if res!=0:assert res.subs(r,3)!=0

