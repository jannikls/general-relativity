"""Independent identities for the strength of the clock bound, two-centre curl and spin tests."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import json,sympy as s
def floor():
    t,v=s.symbols('t v',real=True)
    S=s.sqrt(3);tab=json.load(open("running.json"))
    def at(k):return sum(s.Rational(z)*t**i*S**j for i,j,z in tab[k])
    gamma,h,j,B,Y,L=map(at,["g","h","j","b","Y","L"])
    a0=(2*S-2)*(2*S-3);a1=24-12*S
    F=Y**2-4*B**2+4*j**2*h/3
    P,rem=s.div(F,(t*t-a1)**2,t,extension=S)
    assert rem==0
    coeffs=s.Poly(P.subs(t**2,v+a0),v,extension=S).all_coeffs()
    # rational endpoints enclose sqrt(3), comparisons are in Q
    lo=s.Rational(1732050807568877,10**15);hi=lo+s.Rational(1,10**15)
    assert lo**2<3<hi**2
    def pos(z):
        z=s.radsimp(s.expand(z)).expand()
        r=z.coeff(S);p=z-r*S
        assert p.is_Rational and r.is_Rational and min(p+r*lo,p+r*hi)>0,z
    for z in coeffs:pos(z)
    print("running floor: P(v), descending",coeffs)
    print("v=t²-",a0,". Positive coefficients, t² at equality",a1)
    def sub(z):return s.radsimp(s.expand(z).subs(t,s.sqrt(a1))).expand().simplify()
    assert sub(Y)==0 and sub(gamma**2)==s.Rational(1,2)-S/4
    for z in [a1-a0,sub(h),sub(j*j),sub(B),sub(L),sub(h*(4+L/h)+2*B-j*j/4)]:
        pos(z)
    print("sharp kappa=-1/3, gamma²=",sub(gamma**2),"T and warp inequalities strict")
    t0=2*S*s.Rational(47751,100000)
    def value(z):return s.expand(z.subs(t,t0))
    for z in [t*t-a0,h,B,-Y-4*B,L+Y,4*h+2*B+L+Y-j*j/4]:
        pos(value(z))
    print("q/N=.47751 regular and -M1/(p alpha M) =",s.N(value(-Y)/value(4*B),15))

def curl():
    x,y,d,T=s.symbols("x y d theta",positive=True)
    R=2/d/(x-y);L=2/d/(x+y)
    W=2*T*(1-y*y)*(x-1)/(x*x-y*y)
    def F(v):return T*s.diff(R-L,v)+d*T*(R*s.diff(L,v)-L*s.diff(R,v))
    assert s.cancel(s.diff(W,x)+d*(1-y*y)/2*F(y))==0
    assert s.cancel(s.diff(W,y)-d*(x*x-1)/2*F(x))==0
    print("curl in prolate coordinates OK, omega=2 theta (1-y²)(x-1)/(x²-y²)")
def ode():
    X,u,l,b=s.symbols("X u l b")
    D=X**2-1
    for spin,j,m in [(2,2,s.Rational(5,2)),(-2,2,s.Rational(7,2)),(2,3,s.Rational(9,2)),(1,2,s.Rational(5,2))]:
        a=spin-j;c=1+m+spin
        P=sum(s.rf(a,k)*s.rf(j+spin+1,k)/s.rf(c,k)/s.factorial(k)*((1-X)/2)**k for k in range(1-a))
        # Substitute the exact logarithmic derivative of the power prefactor
        W=m/D
        eq=D*(s.diff(P,X,2)+2*W*s.diff(P,X)+(W**2+s.diff(W,X))*P)+2*(spin+1)*X*(s.diff(P,X)+W*P)-((m*m+2*spin*X*m)/D+(j-spin)*(j+spin+1))*P
        assert s.cancel(eq)==0
        print("formal seed ODE",spin,j,m,"exact residual zero")
    P=(X-1)**2*(X**2+4*X+5)/(X+1)**2
    print("l=2 u=4 regular numerator from exact polynomial")
    # Solve rather than assume the constant term
    r=P+(b-5)*(X-1)**2/(X+1)**2
    eq=s.cancel(s.diff(D*s.diff(r,X),X)-(6+16/D)*r)
    sol=s.solve(s.Poly(eq.as_numer_denom()[0],X).all_coeffs(),b,dict=True)[0]
    print(sol,s.series(r.subs(sol),X,s.oo,4))
    assert s.cancel(eq.subs(sol))==0 and s.expand(s.series(r.subs(sol),X,s.oo,4).removeO()).coeff(X,-3)==-16
if __name__=="__main__":floor();curl();ode()
