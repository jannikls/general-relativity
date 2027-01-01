"""Alternative Ewald split at 3/4 with a separate root solver."""
from guard import verify
verify()
import sys, os, platform, resource, time, math, collections, functools, flint
from flint import arb as A, ctx, arb_poly
def require(cond,*info):
    if not cond: raise ArithmeticError(info)
require(sys.argv[1:] in (["256"],["512"]))
require(sys.version_info[:2]==(3,12) and flint.__version__=="0.9.0")
bits=int(sys.argv[1])
require(bits in (256,512) and __debug__)
ctx.prec=bits
ctx.threads=1
print(platform.python_version(),flint.__version__,ctx,resource.getrlimit(resource.RLIMIT_AS))
for name in 'FLINT OMP OPENBLAS MKL'.split():
    require(os.environ[name+'_NUM_THREADS']=='1')
start=time.monotonic()
pi=A.pi()
y0=A(3).sqrt()/2
s=A(3)/4
eps=A(0,'1e-53')
N=280
def tail(b,j):
    x=(-b).exp()
    return 400*x**j*((j+1)/(1-x)+x/(1-x)**2)
err=tail(pi/s,36)+tail(pi*s,64)+40000*A(50)**N/math.factorial(N)
print('absolute Ewald cut error',err)
require(err<A('1e-53'))
J={'S':pi**2/45, 'H':(A(2).zeta(A(1)/3)-A(2).zeta(A(2)/3))/12,
   'Q':(A(2).zeta(A(1)/4)-A(2).zeta(A(3)/4))/24}
sq=4*J['H']+(48*(-A(200).sqrt()).exp()-4)*J['Q']
print('Epstein',J,'square upper',sq)
require(sq<A('-.09864'))
@functools.cache
def coefficients(g,order):
    # Dimensionless integer shell indices. For twists the dual shifts first coordinate.
    h=g=='H'
    inv=1/y0 if h else A(1)
    direct=collections.defaultdict(lambda:A(0))
    dual=collections.Counter()
    for i in range(-14,15):
        for j in (range(-14,15) if h else [0]):
            a=i*i+j*j+i*j
            if 0<a<=36: direct[a]+=(2*pi*i/order).cos() if order>1 else 1
            r=order*i+(order>1)
            w=order*j
            b=r*r+w*w-r*w
            if b<=64*order**2: dual[b]+=1
    ctx.prec=bits+256
    try:
        # construct exponential generating polynomial for direct integral
        poly=[A(0) for _ in range(N+2)]
        for a,w in direct.items():
            b=A.pi()*a/s*(2/A(3).sqrt() if h else 1)
            d=(-b).exp()
            poly[0]+=w*d*(1+b)/b**2
            poly[1]+=w*d/b
            m=b.expint(1)
            for k in range(2,N+2):
                poly[k]+=w*m
                m=(d-b*m)/(k-1)
        polynomials=[arb_poly([poly[k+u]*(-1)**(k+u)/math.factorial(k) for k in range(N)]) for u in range(3)]
    finally: ctx.prec=bits
    return polynomials,[(pi*s*inv*b/order**2,n) for b,n in dual.items()]
def kernel(z,g,order=1):
    x=z*s
    require(0<=x<50,g,order,x)
    if x==0:
        if order==1:return J[g],A(0),A(0)
        require(g=='S')
        return J[g]*(1-30*(A(order-1)/order**2)**2),A(0),A(0)
    poly,grid=coefficients(g,order)
    a,b,c=[p(x) for p in poly]
    E1=x.expint(1)
    ex=(-x).exp()
    E2=ex-x*E1
    a-=(ex-x*E2)/2
    b+=E2
    c-=E1
    for v,n in grid:
        t=x+v
        e=(-t).exp()
        if g=='S':
            low=(pi/t).sqrt()*t.sqrt().erfc()
            mid=2*(e-t*low)
            top=2*(e-t*mid)/3
            scale=n*s.sqrt()
        else:
            low=e/t
            mid=t.expint(1)
            top=e-t*mid
            scale=n*s
        a+=scale*top
        b-=scale*mid
        c+=scale*low
    return a/s**2+eps,b/s+eps,c+eps
data={'60':(7490,7490,2513,2484),'61':(7537,7537,2511,2483),'70':(7449,7437,2506,2505),
      '71':(7451,7438,2514,2526),'lo':(7239,7653,2462,2435),'hi':(7662,7227,2551,2555)}
def spectrum(tag,o):
    a,b,c,d=data[tag]
    return (A(0),A(a)/100,A(c)) if o=='NO' else (A(0),A(d)-A(b)/100,A(d))
L0=A('26.245')
GN=A('6.70883e-63')
H=A('6.582119569e-13')*A(68170)/A('3.0856775814913673e22')
LD=(1-A('.3027'))*3*H**2/(8*pi*GN)
def cpl(w,u):
    k=-3*(1+w+u)
    peak=-k/(3*u)
    rho=lambda r: r**k*(3*u*(r-1)).exp()
    print('CPL',peak,rho(peak),rho(A(2)))
    return rho(peak),rho(A(2))
peak,future=cpl(A('-.75'),A('-.8'))
cpl(A('-.752'),A('-.86'))
def energy(b,m2,L,D,n,g,r=1):
    f=2*L*b*b-4*J[g]
    fb=4*L*b
    fbb=4*L
    fx=fbx=A(0)
    for d in D:
        q=(m2+d)/(4*pi)
        a,e,h=kernel(q*b,g,r)
        f+=n*a
        fb+=n*q*e
        fbb+=n*q*q*h
        fx+=n*b*e/(4*pi)
        fbx+=n*(e+b*q*h)/(4*pi)
    return f,fb,fbb,fx,fbx
def decimal(x):
    z=(x*10**30+A('.5')).floor().unique_fmpz()
    require(z is not None and abs(x-A(z)/10**30)<A('5e-31'),x)
    return '%d.%030d'%divmod(int(z),10**30)
def critical(D,o,g,n,L,r=1):
    j=2*int(o=='IO')+int(g=='H')
    if n==2:
        # eliminate Lambda analytically
        b=A(['.010','.007','.0025','.0017'][j])
        for i in range(15):
            f,d,h,*_=energy(b,0,A(0),D,2,g)
            step=(b*d-2*f)/(b*h-d)
            if abs(step)<A('1e-44'):break
            b=(b-step).mid()
        p=(-f/(2*b*b)).mid()
    else:
        b=A(['.065','.10','.026','.028'][j])
        x=A([60,17,7,1][j])
        if L<10:
            b*=A('1.55')
            x*=A('.34')
        if r>1:
            x=A({8:17,10:34,16:50}[r])
            b=A('.052')
        for i in range(18):
            f,d,h,u,v=energy(b,x,L,D,n,g,r)
            dx=(f-d*d/h)/(u-d*v/h)
            db=(d-v*dx)/h
            if abs(dx)+abs(db)<A('1e-42'):break
            b,x=(b-db).mid(),(x-dx).mid()
        p=x.sqrt().mid()
    sig=A('1e-35') if n==4 else -A('1e-34')
    def at(t):
        return energy(b,t*t if n==4 else 0,L if n==4 else t,D,n,g,r)
    f,d,*_=at(p-sig)
    gap=f-d*d/(8*(L if n==4 else p-sig))
    neg=at(p+sig)[0]
    require(b>0 and p>0 and gap>0 and neg<0,b,p,gap,neg)
    root=(p-sig).union(p+sig)
    rad=at(root)[1].abs_upper()/(4*(L if n==4 else root))
    size=b+A(0,rad.upper())
    require(size>0 and rad<A('1e-10'),size)
    print('SIGN',g,n,'B',size.str(18),'lower',gap.str(6),'upper',neg.str(6))
    return root,size
def domain(o,n,D,L,p,b):
    m=p if n==4 else A(0)
    rho=L if n==4 else p
    idx=(o=='IO')*2+(n==2)
    Y=A(['2.1','2.06','1.25','2.2'][idx])
    T=b*(A('1.4') if idx==1 else 1)
    Q=[(m*m+d)/(4*pi) for d in D]
    W=lambda x: sum(n*(-q*x).exp() for q in Q)-4
    k=sum(n*q*(-q*T).exp() for q in Q)
    Z=A(3).zeta()
    def harmonics(y):
        x=(-2*pi*y).exp()
        return x/(1-x)+2*pi*y*x/(1-x)**2
    def env(y):return J['S']*y*y+Z*(1+2*harmonics(y))/(pi*y)
    dmax=max(env(Y).upper(),env(y0).upper())-J['H']
    margin=W(T)+k*(T-b)-k*k*dmax/(8*rho)
    require(margin>0 and W(b)>0)
    # Concave deficit with 60 retained rows. Tangent via analytic derivatives.
    def short(t):
        v,g,h,*_=energy(t,m*m,rho,D,n,'S')
        X=(-2*pi*Y).exp()
        C=(4+2*(4-n)*harmonics(Y))*Z/(pi*Y**3)
        cp=n*m*m*X/(pi*Y*(1-X)**2)
        C+=cp*t
        if n==2:C-=n*Z/(pi*Y**3)
        else:
            for j in range(1,61):
                z=m*Y*j*t.sqrt()
                E=n*(-z).exp()/(pi*(j*Y)**3)
                C-=E*(1+z)
                cp+=E*z*z/(2*t)
                h+=E*z**3/(4*t*t)
        return v-C,g-cp,h
    t=A(['.065','.005','.025','.001'][idx])
    for _ in range(5):
        _,g,h=short(t)
        t=(t-g/h).mid()
    v,g,_=short(t)
    cusp=v-g*g/(8*rho)
    require(t>0 and cusp>0,cusp)
    # uniform cover, refine if necessary
    def test(lo,hi):
        z=(sum(n*(-d*hi/(4*pi)).exp() for d in D)/4).log()
        require(z>0)
        return 2*rho*hi**2-4*J['H']+sum(n*kernel(z+d*lo/(4*pi),'H')[0] for d in D)
    for count in (4,8,16,32):
        w=max(test(b.upper()*j/count,b.upper()*(j+1)/count).upper() for j in range(count))
        if w<0:break
    require(w<0)
    print('DOMAIN',o,n,'gap',dmax.str(10),'strip',margin.str(10),'trial',t.str(16),'cusp',cusp.str(10),'cross',count,w.str(9))
def eft(o,n,g,b,D,p):
    weak=A('1.1663785e-29')/b
    grav=GN/b
    e=A('510998950.69')
    eh=22*pi**4/(30375*A('137.035999177')**2*e**4*b**4*L0)
    yuk=(D[-1]+(p*p if n==4 else 0))/(8*pi**2*A('2.4622e14')**2)
    print('EFT',o,n,g,*[v.str(9) for v in (weak,grav,eh,yuk,e*b.sqrt())])
def rows():
    records=[]
    baseline={}
    for tag,L in [('60',L0),('61',L0),('70',L0),('70',LD),('71',LD),('lo',LD),('hi',LD),('60',L0*peak),('60',L0*future)]:
        shifted=tag=='60' and not L.overlaps(L0)
        for o in ('NO','IO'):
            D=spectrum(tag,o)
            for n in ([4] if shifted else [4,2]):
                for g in 'SH':
                    p,b=critical(D,o,g,n,L)
                    value=p/L if n==2 else sum((p*p+d).sqrt() for d in D)
                    row='\t'.join(['ROUND',tag,o,g,str(n),decimal(L),decimal(p),decimal(value)])
                    print(row)
                    records.append(row)
                    if g=='H': domain(o,n,D,L,p,b)
                    if tag=='60' and not shifted:
                        baseline[o,n,g]=p
                        eft(o,n,g,b,D,p)
                    if shifted: print('SHIFT',o,g,(p/baseline[o,n,g]).str(14))
    # Compare only after determining all rows
    with open('results.tsv') as f: target=f.read().splitlines()
    require(target[0]=='record\tinputs\tordering\tgeometry\tdegrees\tLambdaBase\tcritical_parameter\tsum_or_ratio')
    require(len(records)==64 and len(target)==65)
    for i,(l,r) in enumerate(zip(records,target[1:])):require(l==r,i,l,r)
    print('PASS 64 rows 192 numeric cells at 30 places 32 domain and crossing certificates')
if __name__=='__main__':
    rows()
    print('elapsed',time.monotonic()-start,'rss KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
