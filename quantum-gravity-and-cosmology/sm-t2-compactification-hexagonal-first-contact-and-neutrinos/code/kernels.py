"""Folded Epstein kernels and certified tangencies."""
if not __debug__:
    raise RuntimeError("Verification requires enabled assertions on every entry point")
from guard import verify
verify()
from flint import arb as R, ctx
import sys, platform, flint
from functools import lru_cache

N = 408
LIM = 52
def setup(bits):
    if bits not in (256, 512) or len(sys.argv) != 2 or sys.argv[1] != str(bits):
        raise ValueError("Verification requires exactly one precision, 256 or 512")
    if sys.version_info[:2] != (3, 12) or flint.__version__ != "0.9.0":
        raise RuntimeError("Verification requires Python 3.12 and python-flint 0.9.0")
    global pi, lam, err, rt, working
    ctx.prec = working = bits
    ctx.threads = 1
    pi, lam, err, rt = R.pi(), R("26.245"), R(0,R("1e-54")), R(3).sqrt()/2
    table.cache_clear()
    print(platform.python_version(),flint.__version__,
          "bits",bits,"threads",ctx.threads,"guarded moment preparation +256",flush=True)

def shell(shape):
    if shape=="S": return [(i*i,2) for i in range(1,8)]
    mult={}
    for i in range(-11,12):
        for j in range(-11,12):
            n=i*i+j*j+(i*j if shape=="H" else 0)
            if 0<n<=LIM: mult[n]=mult.get(n,0)+1
    return sorted(mult.items())

@lru_cache(None)
def table(shape):
    old=ctx.prec
    try:
        ctx.prec=old+256
        V=[R(0) for _ in range(N+3)]
        modes=[]
        twisted=isinstance(shape,tuple)
        geom=shape[0] if twisted else shape
        scale=R.pi()/(R(3).sqrt()/2 if geom=="H" else 1)
        if twisted:
            _,j,l=shape
            weights={}
            dual={}
            for p in range(-12,13):
                for q in (range(-12,13) if geom=="H" else [0]):
                    n=p*p+p*q+q*q
                    if 0<n<=LIM:
                        weights[n]=weights.get(n,R(0))+(2*R.pi()*p*j/l).cos()
                    if geom=="H":
                        r=l*q+j
                        h=(p*l)**2-p*l*r+r*r
                    else:
                        h=(p*l+j)**2
                    if h<=LIM*l*l:
                        dual[h]=dual.get(h,0)+1
            modes=[(scale*h/l**2,c) for h,c in sorted(dual.items())]
            direct=sorted(weights.items())
        else:
            direct=shell(shape)
        for n,count in direct:
            b=scale*n
            if not twisted: modes.append((b,count))
            d=(-b).exp()
            V[0]+=count*d*(b+1)/b**2
            V[1]+=count*d/b
            a=b.expint(1)
            for i in range(2,len(V)):
                V[i]+=count*a
                a=(d-b*a)/(i-1)
        return V,modes
    finally:
        ctx.prec=old

def U(z,half):
    # E_s, -E_(s-1), E_(s-2)
    if half:
        v=(pi/z).sqrt()*z.sqrt().erfc()
        d=(-z).exp()
        w=2*(d-z*v)
        return 2*(d-z*w)/3,-w,v
    v=z.expint(1)
    d=(-z).exp()
    return d-z*v,-v,d/z

def kernel(z,shape):
    assert z>=0 and z<70, z
    twisted=isinstance(shape,tuple)
    half=(shape[0] if twisted else shape)=="S"
    if twisted and z==0:
        assert half
        r=R(shape[1])/shape[2]
        return pi**2/45*(1-30*r**2*(1-r)**2),R(0),R(0)
    V,modes=table(shape)
    if z==0:
        a,b,c=V[0]+(R(1)/6 if half else R(1)/2),R(0),R(0)
    else:
        a,b,c=(R(0),R(0),R(0)) if twisted else U(z,half)
        d=(-z).exp()
        w=z.expint(1)
        t=d-z*w
        a-= (d-z*t)/2
        b+= t
        c-= w
        e=R(1)
        for i in range(N):
            a+=V[i]*e
            b-=V[i+1]*e
            c+=V[i+2]*e
            e*= -z/(i+1)
    for x,k in modes:
        f,g,h=U(z+x,half)
        a+=k*f
        if z!=0:
            b+=k*g
            c+=k*h
    return a+err,b+err,c+err  # z=0 derivatives are unused

def spec(tag,order):
    d,e,h,j={"60":("74.9","74.9",2513,2484),
             "61":("75.37","75.37",2511,2483),
             "70":("74.49","74.37",2506,2505),
             "71":("74.51","74.38",2514,2526),
             "lo":("72.39","76.53",2462,2435),
             "hi":("76.62","72.27",2551,2555)}[tag]
    if order=="IO": d=e
    return (0,R(d),R(h)) if order=="NO" else (0,R(j)-R(d),R(j))

def evaluate(shape,offsets,n,B,m,L):
    # G=2B^2 f. Derivatives B,B^2,m,Bm.
    v=2*B**2*L-4*kernel(R(0),shape[0] if isinstance(shape,tuple) else shape)[0]
    g=4*B*L
    h=4*L
    r=s=R(0)
    W=R(-4)
    K=R(0)
    for delta in offsets:
        q=(m*m+delta)/(4*pi)
        z=B*q
        a,b,c=kernel(z,shape)
        v+=n*a
        g+=n*b*q
        h+=n*c*q*q
        r+=n*b*B*m/(2*pi)
        s+=n*(b+z*c)*m/(2*pi)
        W+=n*(-z).exp()
        K+=n*q*(-z).exp()
    return v,g,h,r,s,W,K

def show(x): return x.str(41)
def dec(x):
    a=(x*10**30+R(1)/2).floor()
    assert a.is_exact()
    v=int(a.unique_fmpz())
    assert abs(x-R(v)/10**30)<R("5e-31")
    return "%d.%030d"%divmod(v,10**30)
def solve(tag,order,shape,n,L0=None):
    M=n==2
    L0=lam if L0 is None else L0
    offsets=spec(tag,order)
    i=(shape=="H")+2*(order=="IO")
    if M:
        B=R(["0.011","0.017","0.002","0.0016"][i])
        P=R([250,1500,9800,51000][i])
    else:
        B=R(["0.058","0.098","0.019","0.027"][i])
        P=R(["7.7","4.1","2.6","1.01"][i])
    def test(b,p):
        return evaluate(shape,offsets,n,b,R(0) if M else p,p if M else L0)
    for j in range(20):
        v,g,h,r,s,*_=test(B,P)
        if M: r,s=2*B*B,4*B
        dp=(v*h-g*g)/(r*h-g*s)
        db=(r*g-s*v)/(r*h-g*s)
        P,B=(P-dp).mid(),(B-db).mid()
        if abs(dp)<R("1e-42") and abs(db)<R("1e-42"): break
    assert P>0 and B>0
    # Certify by global strong convexity at the safe endpoint and one negative test.
    eps=R("1e-36")*(1000 if M else 1)
    safe=P+eps if M else P-eps
    bad=P-eps if M else P+eps
    v,g,*_=test(B,safe)
    gap=v-g*g/(8*(safe if M else L0))
    neg=test(B,bad)[0]
    assert gap>0 and neg<0,(tag,order,shape,n,B,P,gap,neg)
    box=P+R(0,eps.abs_upper())
    mass=R(0) if M else box
    sm=sum((mass*mass+x).sqrt() for x in offsets)
    # stationary B at exact parameter in box via derivative monotonicity at fixed B
    _,der,_,_,_,W,K=test(B,box)
    Rb=B+R(0,(der.abs_upper()/(4*(box if M else L0))).abs_upper())
    q=[(mass*mass+x)/(4*pi) for x in offsets]
    w=sum(n*(-x*Rb).exp() for x in q)-4
    k=sum(n*x*(-x*Rb).exp() for x in q)
    print(tag,order,shape,n,"LambdaBase",L0.str(10),"P",show(box),
          "RATIO" if M else "SUM",show(box/L0 if M else sm),
          "Btest",show(B),"Bstar",show(Rb),"safeLB",gap.str(6),"badUB",neg.str(6),
          "W",w.str(9),"slope",k.str(7),"Jbudget",(8*(box if M else L0)*w/k**2).str(7),flush=True)
    assert box.rad()<eps*2 and Rb>0
    print("ROUND",tag,order,shape,n,dec(L0),dec(box),dec(box/L0 if M else sm),flush=True)
    return box,Rb

if __name__=="__main__":
    setup(int(sys.argv[1]))
    for tag in ("60","61"):
        for o in ("NO","IO"):
            for n in (4,2):
                for shape in ("S","H"):
                    solve(tag,o,shape,n)

