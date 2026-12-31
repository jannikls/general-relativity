"""Independent two-ended scattering in python-flint. No package imports or data files."""
from flint import ctx,arb as A,acb as C,arb_poly as P,acb_poly as Q
import flint, resource, sys, time, math, json
I=C(0,1)
def enclosure(x):
    return [x.real.str(55),x.imag.str(55)]
def sq(x): return x.real*x.real+x.imag*x.imag
def test(x):
    assert x.contains(0) and abs(x)<A('1e-23'),str(x)
def inflate(e):
    z=A(0,e.upper())
    return C(z,z)
def integral_abs(poly,u):
    return sum(abs(v)*u**(j+1)/(j+1) for j,v in enumerate(poly.coeffs()))
def boundary(kind,l,w,r,horizon,N,series=False):
    # Local coordinate x grows away from each asymptotic end.
    # Both Jost envelopes obey (a g')' - 2 i w g' - (V/a) g = 0.
    X=P([0,1])
    U=1-X if horizon else X
    a=U**2*(1-U)*(A(1)/2)
    L=l*(l+1)
    n=L//2-1
    den=P([1])
    num=(L-(3*U if kind=='B' else 0))*(A(1)/2)
    if kind=='Z':
        den=(2*n+3*U)**2
        num=(8*n*n*(n+1)+12*n*n*U+18*n*U**2+9*U**3)*(A(1)/2)
    num=Q(num) if kind!='M' else Q([num])
    A2=Q(a*den)
    A1=Q(a.derivative()*den)-Q(den)*(2*I*w)
    coeff=[C(1)]
    for j in range(1,N+1):
        tot=C(0)
        for k in range(1,min(5,j)+1):
            m=j-k
            tot+=coeff[m]*(m*((m-1)*A2[k+1]+A1[k])-num[k-1])
        coeff.append(-tot/(j*((j-1)*A2[1]+A1[0])))
    g=Q(coeff)
    if series:return g,g.derivative()
    # Enclose residual including low-order rounding terms, without summing a divergent series.
    res=A2*g.derivative().derivative()+A1*g.derivative()-num*g
    x=1-2/r if horizon else 2/r
    dmin=(2*n)**2 if kind=='Z' else 1
    err=integral_abs(res,x)/dmin
    pot=integral_abs(num,x)/dmin
    eps=err*(pot/w).exp()/w
    t=r+2*(r/2-1).log()
    sign=-1 if horizon else 1
    ph=(sign*I*w*t).exp()
    return (ph*g(x)+inflate(eps),sign*ph*(I*w*g(x)-a(x)*g.derivative()(x))+inflate(err+pot*eps))
def step(kind,l,w,r,h,N,v,d,series=False):
    # Fundamental columns in (psi,D psi), propagated inward from infinity.
    # psi_r = r/(r-2) Dpsi, (Dpsi)_r = [V/f - w^2 r/(r-2)] psi.
    Poly=Q if isinstance(r,C) else P
    x=Poly([r,1])
    L=l*(l+1)
    n=L//2-1
    H=x**3
    F=L*x-(6 if kind=='B' else 0)
    if kind=='Z':
        H*= (n*x+3)**2
        F=2*(n*n*(n+1)*x**3+3*n*n*x*x+9*n*x+9)
    divisor=(H*(x-2)).coeffs()
    rhs=(F*(x-2)-w*w*x*H).coeffs()
    # Complex disk bound on (psi,Dpsi/s) with the infinity norm
    if not series:
        rho=-3*h
        lo=r-rho
        assert lo>2
        s=w+1/(r-2)
        fac=1+2/(lo-2)
        U=(L+6/lo)/lo**2
        if kind=='Z':
            U=2*((n+1)+3/lo+9/n/lo**2+9/n**2/lo**3)/lo**2
        bound=s*fac+(U+w*w*fac)/s
        rem=(rho*bound).exp()/A(3)**(N+1)*3/2
        assert rem<A('1e-48'),str(rem)
    def col(y,z):
        b=[A(y)]
        c=[A(z)]
        for j in range(N):
            b.append((r*c[j]+(c[j-1] if j else 0)-j*b[j])/((r-2)*(j+1)))
            top=sum(rhs[k]*b[j-k] for k in range(min(j+1,len(rhs))))
            bot=sum(divisor[k]*((j+1-k)*c[j+1-k]) for k in range(1,min(j+1,len(divisor))))
            c.append((top-bot)/(divisor[0]*(j+1)))
        if series:return Poly(b),Poly(c)
        e=rem*(y+z/s)
        return P(b)(h)+A(0,e.upper()),P(c)(h)+A(0,(s*e).upper())
    a1,a2=col(1,0)
    b1,b2=col(0,1)
    if series:return lambda t:(a1(t)*v+b1(t)*d,a2(t)*v+b2(t)*d)
    return (a1*v+b1*d,a2*v+b2*d)
def solve(kind,l,f):
    w=A(f)/100
    low=ctx.prec==256
    r=A(math.ceil((67 if low else 110)*100/f))
    v,d=boundary(kind,l,w,r,False,128 if low else 212)
    end=A(9)/4
    while r>end:
        delta=math.floor(min(.15*float(r-2),1.85/float(w))*65536)
        h=-A(delta)/65536
        if r+h<end:h=end-r
        v,d=step(kind,l,w,r,h,182 if low else 268,v,d)
        r+=h
    assert r==end
    y,z=boundary(kind,l,w,r,True,106 if low else 170)
    # y = incoming/T + R outgoing/T, with incoming = conjugate(outgoing).
    test(v.conjugate()*d-d.conjugate()*v-2*I*w)
    W=y*d-z*v
    T=2*I*w/W
    R=(v.conjugate()*z-d.conjugate()*y)/W
    test(sq(T)+sq(R)-1)
    print('WAVE',ctx.prec,kind,l,f,json.dumps(enclosure(R)+enclosure(T)))
    return R,T
def ang():
    # Orthogonal polynomial moments (twice the sum of even coefficients divided by degree+1).
    x=Q([0,1])
    p=1-x*x
    def integ(u):return sum(u[k]*2/(k+1) for k in range(0,len(u),2))
    def P2(c):return Q([3]) if c==2 else (105*x*x-15)*(A(1)/2)
    weights=[]
    for c in (2,4):
        t=P2(c)
        G=integ(9*p**3*t)/integ(p**2*t*t)
        weights.append(G/(c*(c+1)))
    a,b=weights
    test(a*7-3); test(b*350+3)
    test(a*3/A(5).sqrt()+30*A(5).sqrt()*b)
    assert abs(a+30*A(5).sqrt()*b)>A('0.1')  # unnormalized harmonics
    # h1 per unit transmission in an orthonormal x,phi dyad, entries (xx,xphi), phiphi=-xx
    Y=(15*x*x-3)*(A(1)/2)
    shear=p*Y.derivative()
    norm=integ(2*shear**2)
    test(norm-480/A(7))
    def h(m,odd):
        a,b=3*(1+x*x)*(A(1)/2),-3*m*I*x*(A(1)/2)
        return (-b,a) if odd else (a,b)
    def pair(t,u,m):
        a,b=t; e,g=u
        return integ(2*(I*m*Y*(a*e+b*g)+shear*(a*g-b*e)))
    out=[]
    for odd in (False,True):
        for m in (2,-2):
            t,u=h(m,odd),h(-m,odd)
            B=-4*I*(pair(u,t,m)-pair(t,u,-m))/norm
            test(B*25-54*m)
            if m==2:out.append(B.real)
            print('DYAD',ctx.prec,'BB' if odd else 'EE',m,B.str(32))
    return a,b,out
def audit(bits):
    ctx.prec=bits
    a,b,O=ang()
    waves={}
    for l,grid in ((2,[10,30,20,35,50,5,15,25,40,80]),(3,[30,35,45])):
        for f in grid:
            w=A(f)/100
            R,T=waves['B',l,f]=solve('B',l,f)
            Z,H=waves['Z',l,f]=solve('Z',l,f)
            k=A((l-1)*l*(l+1)*(l+2))/12
            q=(k+I*w)/(k-I*w)
            test(H-T);test(Z-q*R)
            L=1-Z*R.conjugate()
            t=sq(T)
            r=sq(R)
            test(L-(t+2*r*w**2/(k*k+w*w)-I*2*r*w*k/(k*k+w*w)))
            print('PHASE',bits,l,f,'RZ/RB',(Z/R).str(32),'CV/t',(L.real/t).str(32),'CU',(-L.imag).str(32))
            if l!=2:continue
            for V,U in [(1,0),(0,1),(0,0),(-2,3),(L.imag,L.real)]:
                common=w*((V+I*U)*L).real
                S2=common*a*3/A(5).sqrt()
                S4=common*b
                test(S2+30*A(5).sqrt()*S4)
                if V==0 and U==0: test(S2);test(S4)
            if f==10:
                assert abs(L.real/t-A('1633.453677'))<A('0.0000005')
                assert abs(L.real-t)>A('0.004')
                assert abs(L.real-t-r*w*w/(k*k+w*w))>A('0.002')
                assert abs(S4).upper()<A('1e-23')
                print('REJECT absorb-only, half-flip, unnormalized ratio')
            if f==30:
                assert abs(-L.imag-A('0.2773230627764'))<A('5e-14')
                assert abs(Z-q.conjugate()*R)>A('0.56')
                assert -L.imag>A('0.27') and -2*L.imag>A('0.55')
                assert abs((a*3/A(5).sqrt()+29*A(5).sqrt()*b)*w*L.real)>A('1e-4')
                print('REJECT inverse phase, omit U, reverse U, coefficient 29')
            if f in (20,35,50):
                for i,(tag,X,Y) in enumerate([('EE',Z,H),('BB',R,T)]):
                    S=-O[i]*(1-sq(X))/6
                    B=O[i]*sq(Y)
                    test(6*S+B);assert abs(6*S-B)>A('0.007')
                    print('ODDLAW',bits,f,tag,'S/w',S.str(33),'B/w',B.str(33),'REJECT positive antipode')
    for l,f in ((1,35),(2,35),(1,30),(3,30)):
        waves['M',l,f]=solve('M',l,f)
    for i,j,c,f in ((1,1,2,35),(1,2,3,35),(1,3,2,30)):
        ri,ti=waves['M',i,f]; rj,tj=waves['M',j,f]
        y=(-1)**c-ri*rj.conjugate(); z=(-1)**c*ti*tj.conjugate()
        if i==j:test(y-z)
        else:assert abs(y-z)>1
        print('MAXWELL',bits,i,j,c,f,y.str(30),z.str(30),'REJECT mixed equality' if i!=j else 'equal')
    print('PASS',bits,len(waves),'waves')
if __name__=='__main__':
    print(sys.version,flint.__version__,flint.__FLINT_VERSION__)
    t=time.monotonic()
    for b in (256,512):audit(b)
    print('elapsed',time.monotonic()-t,'ru_maxrss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
