"""Finite symbolic identities. The upper-interval integral is in well_check.cpp."""
import sympy as s

def zero(expr):
    if s.factor(expr) != 0:
        raise ArithmeticError(str(s.factor(expr)))

x=s.Symbol("x")
def project(poly,n):
    # x=cos(tau), convert each x^j to its cosine series.
    return s.factor(sum(v*(1 if n==0 else 2)*s.binomial(j,(j-n)//2)/2**j
                    for (j,),v in s.Poly(s.expand(poly),x).terms() if j>=n and (j-n)%2==0))

def outer(b,c,fifth):
    U,V,D=s.symbols('U V D')
    lam=5*b**2/6+3*c/4
    a=U*x
    p=b*U**2*(s.Rational(1,2)-s.chebyshevt(2,x)/6)
    force=2*b*a*p+c*a**3
    zero(project(force,1)-lam*U**3)
    w=-project(force,3)/8
    q=V*x+w*s.chebyshevt(3,x)
    lap2=2*(D**2+U**2-lam*U**4)
    f4=b*(p**2+2*a*q)+3*c*a*a*p+b*(lap2*(s.Rational(1,2)-s.chebyshevt(2,x)/6)+4*U**2*s.chebyshevt(2,x)/6)
    z=sum(project(f4,n)*s.chebyshevt(n,x)/(1-n*n) for n in (0,2,4))
    f5=project(2*b*(a*z+p*q)+3*c*(a*a*q+a*p*p)+fifth*a**5,1)
    zero(s.diff(f5,V)-3*lam*U**2)
    zero(w-U**3/(16 if b else -192))
    zero(z.subs(x,1)-((80*D**2-87*U**4+64*U**2+48*U*V)/48 if b else 0))
    zero(f5.subs(V,0)-(19*D**2*U/4-195*U**5/32+17*U**3/4 if b else -3*U**5/512))
    print("b,c,lambda",b,c,lam,"p3,3",w,"p4(0)",s.factor(z.subs(x,1)),"L V source",s.expand(f5.subs(V,0)))

    # Slow diagonal after the change I+epsilon*S
    S1=2*p/U
    zero(project((2*b*p+3*c*a*a)*x+2*b*a*S1,1)-3*lam*U**2)
    A=s.sqrt(2/lam)
    f=s.Rational(-65,6) if b else -s.Rational(3,2)
    d=-s.Rational(19,18) if b else 0
    d1=-s.Rational(8,9) if b else 0
    q,y=s.symbols('q y')
    zero(f5.subs({U:A*q,D:A*y,V:0})/A-f*q**5-d*(-2*q**3-6*q*y**2)+4*d1*q**3)
    ell=-4*f/15
    k=s.sqrt(3 if b else 8)
    g=A**2*(b*b+3*c/2+(2*b*b/15 if b else 0))
    pstar=-k*ell-g/(3*k)
    zero(pstar+(142*k/45 if b else 17*k/30))
    print("ell",ell,"g",g,"p*",pstar)

def jost():
    v=s.Symbol('v',positive=True)
    D=v*v+x*x
    k=s.sqrt(8)
    T=s.chebyshevt(3,x)
    B=x/4-s.chebyshevt(5,x)/8+T/8
    zero(B-(-2*x**5+3*x**3-3*x/4))
    phi=4*s.atan(x/v)
    ang=lambda f:(1-x*x)*f.diff(x,2)-x*f.diff(x)
    zero(phi.diff(v,2)+ang(phi)+4*x*v*(v*v-x*x)/D**2)
    R=T+(-2*v*T/k+B)/D
    zero(R.diff(v,2)+2*k*R.diff(v)+ang(R)+(9-8*v*v*x*x/D**2)*R)
    zero(project(16*x*x*T/3,3)-s.Rational(8,3))
    print("SG flat equation, adjoint, action verified")
if __name__=="__main__":
    outer(s.S(0),s.Rational(1,6),-s.Rational(1,120))
    outer(s.Rational(3,2),-s.Rational(1,2),s.S(0))
    jost()
