import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Recompute the raw 10+4 projections, then verify the two chart systems."""
import sys
from pathlib import Path
import sympy as S
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmg_fluid_raw as raw
from scaled import equations
check=raw.check

def background():
    q,a,n,z,x=S.symbols('q a n z x')
    g=1+q
    F=(1+q*a)/g
    U=(1+3*q)*a+2
    N=z*n
    m=N-2*F
    l=1-a+m-q*N
    h=(1-a)*(2*F-(z-1)*n)/g
    H=(1+q*a)/(1-a)
    da=(1-a)*((1+a*q)*N-U/g)
    G=(n+2)*U+N*(2*q-8-(13*q+3)*a+n*(q*q-q-2-a*q*g)+N*(a*q*g-3*q*q+q+4))
    dn=G/(g*(1-z))
    check('regularized background',
          da-m*(1-q*z*a*a)-q*a*z*h*(1-H)+l*a,
          h.diff(z)*2*z*l+h.diff(n)*dn+h.diff(a)*da-h*(2-g*N-2*q*a*N-2*l),
          da+l*a-m+q*a*a*N,
          G.subs(z,1)-2*((1-q*q)*n*n+(q-3-(5*q+1)*a)*n+(3*q+1)*a+2))
    for k,t,f in [(0,x/(2*(1-x)),1/(2*(1-x)*l)),(1,(1+x)/(1-x),x/((1-x*x)*l))]:
        check('radial Taylor chart '+str(k),x*t.diff(x)-2*t*l*f)
    d,u=S.symbols('d u')
    m=u*(2*F-g*d/(1-a))/(1-u)
    N=2*F+m
    l=1-a+m-q*N
    da=m-a*l-q*a*a*N
    dd=d*(-2*q*a*(1+2*(1+q*a)/g)-(g+2*q*a)*m)
    dN=(2*q*da/g-g*u*((dd-2*l*d)/(1-a)+d*da/(1-a)**2)-2*l*u*N)/(1-u)
    check('exterior compactification',dd-d*(2-(g+2*q*a)*N),
          N.diff(a)*da+N.diff(d)*dd-N.diff(u)*2*u*l-dN)

def wave():
    q,t,a,h,n,m,l,H,da,dN,s,x=S.symbols('q z a h n m L H da dN s xi')
    y=S.symbols('K B C M P')
    K,B,C,M,P=y
    g=1+q
    b=s*(1-a)
    N=t*n
    w=q*a*N-1
    v=l+a*(q*N-1)
    Z=1+x*(2*h*H-a*a)
    mp=-2*q*da/g+(l+w)*m-q*a*(q*N-1)*N+(1-q)*dN
    ef=-2*(2*q*N*n+2*h-6*h*H-2*a*(m-a))
    ek=6*Z+2*x*a*(2*m+a)-4*x*h-2*t*(2*h*H-a*a)
    r=4*a+q*(m+2*a)
    d=b*(b+v)-s*da
    e=2*b+v
    sp=-2*n*(K+x*C)-M-(b+2*m)*P
    sk=(t*r*b+ek+t*d)*K+(t*r-N-2+t*e-w)*B+(g*x*t*a*b+ek*x-2*t*Z*g)*C+(g*x*t*a-t*(1-q))*M+2*t*(-m*(1-q)+(q*N+1)*a*g)*P+2*x*a*sp
    sc=(ef+4*(m-a)*b)*K+4*(m-a)*B+(ef*x+4*Z+3*x*m*b+x*d)*C+(3*x*m-5*q*N+2+x*e-w)*M-2*(2*q*N*m-2*(m-a)+mp)*P-2*(m-a)*sp
    rows=equations(q,s,t,a,h,n,m,l,H,da,dN,*y,B,sk/(1-t),M,sc/(1-x),sp)
    check('xi=qz five polar rows',*[S.cancel(v.subs(t,x/q)) for v in rows])
    check('cone Frobenius exponent',(-sc.diff(M)).subs(x,1)-
          (w-2*b-v-3*m+5*q*N-2-2*(m-a)))
    # u=1/z, q=xi*u. The limit here holds in the overlap, not at xi=1.
    u,D=S.symbols('u density')
    def limit(f):
        f=S.cancel(f.subs({t:1/u,h:D*u,n:2*u,q:x*u,a:0,m:0,l:1,H:1,da:0,dN:0}))
        return f.subs(u,0)
    check('limiting wave block',limit(sc)-(4+x*s*(s+1))*C-(3+x*(2*s+1))*M,
          limit(sk/(1-t)).subs(x,0)-(-s*(s+1)*K-(2*s+1)*B+2*C+M))
    A=S.Matrix([B-2*K,-s*(s+1)*K-(2*s+3)*B+2*C+M,M-4*C,4*C-M,-M-(s+3)*P]).jacobian(y)
    J=S.Matrix([[0,0,1,1,0]])
    v=S.Matrix([S.Rational(6,5)/((s+2)*(s+3)),S.Rational(12,5)/((s+2)*(s+3)),S.Rational(1,5),S.Rational(4,5),-S.Rational(4,5)/(s+3)])
    check('Newtonian applied tide left and right vectors',*(J*A),*(A*v),*(J*v-S.eye(1)))
    r=S.symbols('r')
    check('slow and stable exponents',A.charpoly(r).as_expr()-r*(r+5)*(r+s+2)*(r+s+3)**2)
def bounds():
    """Exact rational comparisons for the elementary estimates in sections 4–7."""
    Q=S.Rational
    g=Q(10106,10000)
    A=Q(2,5)
    F=(1-(g-1)*A)/g
    L=Q(81,100)
    B=Q(52,5)
    def verify(tag,*values):
        if not all(values):
            raise ArithmeticError(tag)
        print('PASS',tag,len(values))
    verify('spherical bootstrap',7/(1+A)>2,(12*g-2*F)*70/69<B,
           1-B/70-2*(g-1)>L,6*A+g*B<13,
           B/(1-13/(2*L*70))<12,64*Q(56,1000)+11/(64*L)<4,
           *[L*a>(B+2*a*a)/z for a,z in [(A,70),(Q(56,1000),4096)]])
    # At the light cone v>=L, m>-.16, N<2.
    verify('negative residue',-1-2*Q(341,1000)-L+5*Q(16,100)+10*(g-1)-2<0)
    # e^x <= 1/(1-x) for 0 <= x < 1 and log(10^8) < 19.
    verify('upper exponential and logarithm',sum(Q(19)**j/S.factorial(j) for j in range(32))>10**8,
           1+4/Q(7,10)<7,7/(1-Q(7,10000))<8,500*Q(19,10**8)<Q(1,10000))
    verify('matched plane constants',Q(1,3)-Q(112,10000)>Q(32,100),
           Q(1,5)+56000*Q(19,10**6)<2,5**10<10**8,
           Q(5,3)*2/Q(32,100)<11)
    db=Q(1024,1000)*Q(32,100000)
    df=(Q(180,100)+db)*db+Q(26,1000)*Q(32,100000)
    verify('complex frequency perturbation',(df+Q(96,1000)*db)*32768/32767<Q(2,1000),
           2*db*32768/32767<Q(2,1000),4*Q(25,1000)*db<Q(2,1000))

if __name__=='__main__':
    raw.indices()
    raw.similarity()
    raw.newtonian()
    raw.lift()
    background()
    wave()
    bounds()
