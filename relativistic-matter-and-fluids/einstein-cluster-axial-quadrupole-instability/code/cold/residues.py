"""Exact polynomial cancellation and sign checks for the flux comparison."""
from math import comb
from sympy import symbols, expand, cancel, factor, fraction, Rational as R, Poly, diff, chebyshevt

def prove():
    if not __debug__:
        raise RuntimeError("run without -O")
    p,b,c,w,d,k,g,h=symbols('p b c w d k g h')
    G=p+w
    D=(p+b)*(p+c)+4*w*p
    t=2*k*(1-w)*w
    t0=-2*d*w*(c+p*(1-w)-p*w*(p+b)/16)
    v0=4*G**2+2*d*w*(3*G+(1-w)*(p-w))
    T=(1+p/4)*D+t0
    V=v0*D+2*d*t*t*(w*c+5*w*p-p*(p+b))
    U=-2*d*w*t*(3*p+c+p*(p+b-2*w)/4)
    J=V*(1+p/4)+t0*v0+d*d*k*k*p*w**3*(1-w)**2*(w+4)**2
    assert expand(V*T+U**2-D*J)==0
    coeff=[[0,0,0,0,0],[3,3,3,3,3],[-12,-9,-6,-3,0],
           [27,9,-1,-3,3],[-48,12,8,-12,0],[75,-75,55,-15,3]]
    for n,terms in enumerate(coeff):
        a=sum(e*comb(4,j)*g**j*(1-g)**(4-j) for j,e in enumerate(terms))
        assert expand(2*g*a-3*(chebyshevt(n,2*g-1)-(-1)**n))==0
    print("flux cancellation and all six Bernstein rows PASS")

    # Omit the overall k in U and restore k^2 when multiplying.
    u=w/(1+2*w)
    Wd=(d-u)*(1+2*w)**2
    B=d*(1+4*w)-6*w*u
    C=d*(1+2*w-w*w/2)-6*w*u
    subs={b:B,c:C,p:g-w}
    D=D.subs(subs)
    T=T.subs(subs)
    U=U.subs(subs).subs(k,1)
    V=V.subs(subs).subs(k**2,1/(1+2*w))
    a=4*d*w**2*(w-1)*(2*w+1)/expand(d*(2*w+1)**2+w*(1-4*w))
    adot=diff(a,w)*Wd+diff(a,d)*h
    gd=Wd+2*(1-w)*(g-w)
    Gcorr=(3-w)*a+adot-(d-u)*(1+2*w)*a
    A=(V+(2*U*a-T*a*a+D*(Gcorr*g-a*gd))/(1+2*w))
    # Check values and derivative as univariate coefficient identities.
    from sympy.polys.fields import field
    from sympy import QQ
    fld,*gens=field("w,d,h,g",QQ)
    val=lambda f: fld.from_expr(f)
    G=gens[-1]
    aa=val(A)
    assert not val(U-a*T).numer.evaluate(3,0)
    assert not aa.numer.evaluate(3,0)
    L=factor((aa/G/val(D)).as_expr().subs(g,0))
    # Exact signs on 1<r and simple unique positive offsets.
    r,z=symbols('r z')
    K=R(1331,1536)
    u=K*(r-1)**2/r**3
    vals={w:u/(1-2*u),d:2*K*(r-1)/r**3,h:2*K*(3-2*r)/r**3}
    Rfield,_=field('r',QQ)
    L=Rfield.from_expr(L.subs(vals)).as_expr()
    for pol in fraction(L):
        terms=Poly(pol.subs(r,z+1),z).all_coeffs()
        assert min(terms)>=0 and max(terms)>0
    print("g double pole removed and remaining residue strictly positive PASS")
    B,C=cancel(B.subs(vals)),cancel(C.subs(vals))
    for X,left,right in [(B,R(453,100),R(454,100)),(C,R(363,100),R(364,100))]:
        num,den=fraction(X)
        assert all(t>0 for t in Poly(den.subs(r,z+1),z).all_coeffs())
        seq=[1 if t>0 else -1 for t in Poly(num.subs(r,z+1),z).all_coeffs() if t!=0]
        assert sum(a!=b for a,b in zip(seq,seq[1:]))==1
        assert X.subs(r,left)>0>X.subs(r,right)
    print("unique crossings C in (3.63,3.64) and B in (4.53,4.54) PASS")
    w=vals[w]
    def positive(y,a=R(29,8),b=5):
        for pol in fraction(cancel(y)):
            poly=Poly(pol,r)
            # Map [a,b] to the nonnegative ray.
            m=poly.degree()
            coeff=Poly(sum(v*(a+b*z)**j*(1+z)**(m-j) for (j,),v in poly.terms()),z).all_coeffs()
            assert coeff[0]>0 and coeff[-1]>0 and all(t>=0 for t in coeff)
    # Compare against a frequency even at the largest possible lapse.
    a5sq=1-2*u.subs(r,5)
    pt=-(R(33,10000)*r)**2/a5sq
    positive(-((pt+B)*(pt+C)+4*w*pt))
    positive(w-(R(11,1000)*r/R(7,10))**2)
    positive(2*w+B-(R(11,1000)*r/R(7,10))**2)
    print("no outer pole for 0.0033 <= Im Lambda <= 0.011 on axis PASS")

if __name__=="__main__":
    prove()
