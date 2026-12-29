if not __debug__: raise SystemExit("Refusing optimized Python (-O/-OO)")
"""Independent rational checks on the two small-frequency charts and the current."""
from sympy import symbols, Integer, Rational, prod, cancel, diff, factor, I, expand, re, conjugate
def run():
    x,z,s,lam=symbols('xi z s lambda')
    b,p,c=Rational(63,64),Integer(1),Integer(3)
    d=-p-b-c
    roots=[b,p,c,d]
    count=0
    def same(a,b):
        nonlocal count
        assert cancel(a-b)==0
        count+=1
    for a in [0,Rational(3,8)]:
        L=1/(a*a+sum(v*v for v in roots)/2)
        def A(y):return y*y+a*a
        def residue(y):return 1/abs(-L*prod(y-v for v in roots if v!=y))
        for sig,r0,o,t,g in [(1,p,b,c,d),(-1,c,d,p,b)]:
            K=(t-o)/(t-r0)
            D=K*(g-r0)/(g-o)
            v=(Rational(3,2)-r0)/(Rational(3,2)-o)
            X=K*v
            Y=X/D
            rho=(r0-o)*v
            r=(r0-o*v*x)/(1-v*x)
            assert 0<Y<X<1 and 0<abs(v)<1 and sig*rho>0
            same(r.subs(x,1),Rational(3,2))
            delta=factor(-L*prod(r-y for y in roots))
            U=factor(sig*x*diff(r,x)/delta)
            for func in (lambda u:1,A):
                j,k,l=[residue(y)*func(y) for y in [r0,t,g]]
                same(U*func(r),j+(k*X-l*Y)*x/(1-X*x)+l*Y*(X-Y)*x*x/((1-X*x)*(1-Y*x)))
            V=sig*x*diff(r,x)*(s*r**2+lam+2*sig*z*r)
            same(V,abs(rho)*(x*(s*r0*r0+lam+2*sig*z*r0)/(1-v*x)**2+
                             2*rho*x**2*(s*r0+sig*z)/(1-v*x)**3+
                             s*rho**2*x**3/(1-v*x)**4))
            assert 2*residue(r0)*A(r0)*Rational(28,10000)<1
    # Encode w*d/dy on each independent variable in the current.
    a,U,V,Y,Z,H,K,t,g,Br,Bd,j,Dr,Di,Wr,Wi=symbols('a U V Y Z H K t g Br Bd j Dr Di Wr Wi',real=True)
    P=a+I
    J=H+I*K
    psi=U+I*V
    speed=Y+I*Z
    W=Wr+I*Wi
    D=Dr+I*Di
    adv=J*speed
    acc=(J*(g+I*t)**2+x*D*(j+W))*psi
    acc=acc.subs(x,1) # D absorbs w
    energy=re(P*speed*conjugate(psi))+t*Br*(U**2+V**2)
    lhs=sum(diff(energy,v)*u for v,u in zip([U,V,Y,Z,Br],[re(adv),adv.as_real_imag()[1],re(acc),acc.as_real_imag()[1],Bd]))
    aa=re(P*conjugate(J))
    C=-re(P*J)-Br**2*(H**2+K**2)/aa+j*re(P*D)/t**2+(-2*g*re(-I*P*J)+Bd)/t+(g*g*re(P*J)+re(P*D*W))/t**2
    shift=speed+t*Br*conjugate(J)*psi/aa
    same(lhs,aa*shift*conjugate(shift)+t*t*C*(U**2+V**2))
    e=a*(1+a*a)
    same(re(P*(1+I*a)),0)
    same(re(P*(I*a*(1+I*a)-I*e)),0)
    # Bernstein representation after affine substitution
    x,y,z,l,u,theta=symbols('x y z l u theta')
    def Q(v):return x+y*v+z*v*v
    same(Q(l+(u-l)*theta),Q(l)*(1-theta)**2+2*(x+(l+u)*y/2+l*u*z)*theta*(1-theta)+Q(u)*theta**2)
    print('PASS two geometries, four charts, current, double contact and Bernstein controls',count)
if __name__=='__main__':run()
