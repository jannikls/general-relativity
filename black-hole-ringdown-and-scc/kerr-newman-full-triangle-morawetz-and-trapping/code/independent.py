if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
"""Independent calculation. Only external mathematical data are the 38 trial integers.
Direct Liouville conjugation of the pencil in ordinary x by Arb power series.
Run on the numerical host. No package modules imported."""
from pathlib import Path
from flint import ctx,arb,arb_series as Series
import sympy as sp
ctx.prec=320
ctx.cap=5
def require(test,tag):
    if not test: raise ArithmeticError(tag)
def show(label,x):
    print(label,x.str(23))
def spin_density():
    # Weight s^3 dtheta=(1-c^2) dc. Test the form modulo a total
    # derivative by its two Euler operators, without choosing a primitive.
    v,d,z,p,r,u,w=sp.symbols('v d z p r u w')
    t=1-v*v
    Q=3*d/(4-d*d)
    b=2*Q/(1-Q**2)
    l=1+Q*b
    C=3/(2*Q)
    h=6*d*d/(16-d*d)
    # Divide components by s^(3/2),s^(5/2). u=p_c,w=r_c.
    A=-(C+z*b*v)*p+t*w-4*v*r+z*l*t*r
    B=(C+z*b*v)*r-u+z*l*p
    norm=lambda a,b:a*a+t*b*b
    alt=norm(A-d*p/2,B-d*r/2)-((C+d/2)**2+(z*b)**2)*norm(p,r)
    Y=-u-d*r
    rem=t*(Y**2-z*(2+h)*Y*p/2+z**2*p*p)+t*t*(w*w+z*(4-h)*w*r/3+z*z*r*r)
    H=sp.cancel(t*(alt-rem))
    primitive=sp.factor((p*H.diff(u)+r*H.diff(w))/2)
    require(sp.cancel(H-primitive.diff(v)-u*primitive.diff(p)-w*primitive.diff(r))==0,'total derivative')
    for pole in (-1,1):require(primitive.subs(v,pole)==0,'pole')
    print('weighted angular Euler residuals zero, recovered boundary vanishes at both poles')
    for pair,ev in [((1,0),-C),((d*v,-1),C+d)]:
        sub={z:0,p:pair[0],r:pair[1],u:sp.diff(pair[0],v),w:0}
        require(all(sp.cancel(exp.subs(sub))==0 for exp in [A-ev*p,B-ev*r]),'static')
    print('both static edges exact')
def optics():
    r,M,S,a,mu,x,u,K=sp.symbols('r M S a mu x u K')
    A=a*a-a*mu
    k=M**2-S
    delta=r*r-2*M*r+S
    R=(r*r+A)**2-K*delta
    # First eliminate the level, then eliminate the auxiliary square.
    G=sp.cancel(sp.resultant(R,R.diff(r),K)/(2*(r*r+A)))
    p=u**3-(M**2+A+2*k)*u-2*M*k
    require(sp.expand(G.subs(r,M+u)+p)==0,'double root')
    y=-K/(x+2)
    z=sp.discriminant(sp.cancel((r*r+A+y)**2-R),r)
    P=sp.cancel(z*(x+2)**3/(4*K*K))
    H=M**2*(x+2)**3/x-S*(x+2)**2+2*A*(x+2)
    require(sp.cancel(P-x*(H-K))==0,'resolvent')
    require(sp.expand(sp.discriminant(R,r)-4*K**2*sp.discriminant(P,x))==0,'disc')
    require(sp.cancel(R.subs({K:H,r:M+2*M/x})-H.diff(x)**2/4)==0,'contact')
    require(sp.cancel(H.diff(x).subs(x,2*M/u)*u+2*p)==0,'coordinate')
    print('level resultant, quadratic discriminant, quartic discriminant, contact and inverse coordinate exact')
def angular_trial():
    n=list(map(int,Path('triangle/trial.txt').read_text().split()))
    require(len(n)==38,'trial length')
    v=sp.Symbol('v')
    Q,a,w=map(sp.Rational,['24/25','11/40','7/4'])
    l=(1+Q*Q)/(1-Q*Q)
    b=2*Q/(1-Q*Q)
    L=sp.Rational(n[0],10**14)
    # Jacobi recurrence via SymPy. Compute adjoint from weight, integrate
    # using the polynomial antiderivative, no quadrature or fitted index.
    def poly(data,i,j):
        return sum(sp.Rational(c,10**14)*sp.jacobi(k,i,j,v) for k,c in enumerate(data))
    P=poly(n[1:20],2,0)
    R=poly(n[20:],3,1)
    t=1-v*v
    W=(1-v)**2
    m=3/(2*Q)-a*w*b*v
    U=-(m+L)*P+(W*t*R).diff(v).cancel()/W-a*w*l*t*R
    V=(m-L)*R-P.diff(v)-a*w*l*P
    def integral(p,r):
        F=sp.Poly(sp.cancel(W*(p*p+t*r*r)),v).integrate()
        return F.eval(1)-F.eval(-1)
    ratio=integral(U,V)/integral(P,R)
    require(0<ratio<sp.Rational(4,10**25),'spectral residual')
    print('L',L,'squared residual',ratio.evalf(24),'strictly <4e-25')
    return arb(n[0])/10**14+arb('0 +/- 1e-6')
def centre(D,k,impact=0):
    # Positive solution in all cases used here. Every proposed endpoint
    # checked by directed signs, independent of the iteration.
    B=1+D+k-impact
    a=arb(2)
    for i in range(10):a=((4+B*a**2+2*k*a**3)/(2*B+3*k*a)/a).mid()
    eps=arb('1e-60')
    test=lambda t:t*t*(B+k*t)-4
    require(a>eps and test(a-eps)<0 and test(a+eps)>0,'centre')
    return a+arb('0 +/- 1e-60')
def pencil(x,Q,aa,eps,normal):
    # Return ds derivative operator and Liouville correction incl. W.
    y=x+2
    t=x+2/(1-Q*Q)
    W=1/(t*y**(3*eps))
    speed=(x*y/normal).sqrt()
    def ds(g):return speed*g.derivative()
    rho=(x*y*W**2*normal).sqrt().sqrt()
    return ds,ds(ds(rho))/rho
def rawF(x,Q,aa):
    bta=2*Q*Q/(1-Q*Q)
    return (x+2)**3/x-(x+2)**2*Q**2-(x+2+bta)*(x-bta)*aa
def obstruction(L):
    a=arb(11)/40
    Q=arb(24)/25
    D=1-Q**2
    w=arb(7)/4
    k=D-a*a
    b=2*Q/D
    C=3/(2*Q)
    require(k>0 and a*b*w<12,'physical')
    c=centre(D,k,-a/w)
    shift=2+2*k*(c+2)**2
    show('centre',c)
    pts=[]
    for r in ['0.01','2','2000','10000000']:
        x=Series([arb(r),1])
        F=rawF(x,Q,a*a)
        t=x+2/D
        N=F-(a*b)**2+2*a*(x+2)/w+shift
        ds,corr=pencil(x,Q,a*a,-1,N)
        coeff=(F*w*w+2*a*w*t-L**2+C*C+b*(L+C)/t)/N-corr
        pts.append(coeff[0])
        show('raw P('+r+')',pts[-1])
    require(pts[0]>pts[1] and pts[2]>pts[1] and pts[2]>pts[3],'extrema')
    print('true angular level forces down/up/down')
def frontier():
    X=sp.Rational(961274326471,500000000000)
    k=sp.Rational(1,10**14)
    q=2+(1+X)*k-4/X**2
    require(sp.Rational('0.917805520')<q<sp.Rational('0.917805522999528210') and 1-q>k,'q')
    print('exact frontier charge',q,q.evalf(30))
    Q=(arb(int(q.p))/int(q.q)).sqrt()
    C=3/(2*Q)
    L=(C*C+4).sqrt()
    D=1-Q*Q
    aa=D-arb('1e-14')
    x=Series([arb(26121)/5000,1])
    b=2*Q/D
    F=rawF(x,Q,aa)
    for eps in (1,-1):
        for e,alpha in [(1,arb(2)/5),(arb(1)/10,arb(1)/3)]:
            N=F-(1-e)*aa*b*b
            ds,corr=pencil(x,Q,aa,eps,N)
            V=(L**2-C**2-b*(L-eps*C)/(x+2/D))/N+corr
            c=arb(int(X.p))/int(X.q)
            Z=(x-c)/(x+c)
            f=Z+alpha*Z**2
            val=(-f*V.derivative()-ds(ds(f)).derivative()/2)[0]
            show('eps=%d eta=%.1f bulk*s_x'%(eps,float(e)),val)
            require(val<arb('-2e-12') if e==1 else val>0,'static witness')
if __name__=='__main__':
    spin_density()
    optics()
    obstruction(angular_trial())
    frontier()
    print('PASS')
