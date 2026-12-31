"""Dyadic cover in charge squared and spin. Directed Arb comparisons only."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O and PYTHONOPTIMIZE.")
from flint import arb as A, fmpq as Q,ctx
import flint,socket,time
from collections import Counter
ctx.threads=1
def r(a,b=1):return A(Q(a,b))
def verify():
    target=r(64015,100000);share=r(9504,10000)**2;lin=r(3695,10000)
    beta=r(505,1000);loss=r(403,1000)
    # integrate in x=exp(-t/2) with probability 3 x^2 dx, Jensen on each stratum
    n=16
    bins=[]
    for i in range(n):
        a,b=Q(i,n),Q(i+1,n)
        bins.append((A(b**3-a**3),A(3*(b**5-a**5)/5),A(3*(b**7-a**7)/7)))
    assert A.pi()**2>r(986,100) and (r(32,100))**2<r(104,1000)
    assert 4*r(32,100)*r(193,100)<A.pi()
    def flow(za,zb,J):
        T=8*zb/3
        k=(r(65,100)*8*za/3).min(A(1))
        z0=4*r(193,100)*J
        den=(1+k)**2-z0**2/r(986,100)
        assert den>0
        D=z0**2/(15*den)
        if not T*(1+D)<r(3399,1000):return A(0)
        if not (T*(1+D)<r(126,100) or D<r(1,3)):return A(0)
        E=sum((w*w/(w+beta*T*(v+D*v2)) for w,v,v2 in bins),A(0))
        return target*E-loss*J**2*3/7
    # Analytic corner. z<=.01, j<=.32, D <= d*j^2.
    d=(4*r(193,100))**2/(15*(1-(4*r(193,100)*r(32,100))**2/r(986,100)))
    e=beta*8/3*r(3,5); f=loss*3/7+target*beta*8/3*r(1,100)*d*3/7
    corner=target*(1-e*r(1,100))-f*r(32,100)**2
    assert e*(1+r(1,100))<1 and corner**2>(1+r(1,100))*f and corner>lin and corner>r(613,1000)
    print('corner D/j^2 <=',d.str(12),'e',e.str(12),'f',f.str(12),'c lower',corner.str(12))
    count=Counter()
    def box(a,b,l,h,depth=0):
        za,zb,L,J=map(A,(a,b,l,h))
        disc=za**2+4*L**2
        if disc>1:
            count['outside']+=1
            return
        base=((1+za)/2)**2
        gap=(1-disc.sqrt())**2/4
        if gap<(1-target)*L**2 and gap<(1-share)*(base+L**2) and gap<(1-(1+zb)*lin-lin**2*J**2)*L**2:
            count['BKS']+=1
            return
        if h<=Q(32,100):
            c=flow(za,zb,J)
            t=(1+za)*c+c*c*L**2
            if (t>target or b<=Q(1,100)) and c>lin and (1-t)*J**2<(1-share)*(base+J**2):
                count['IMCF']+=1
                return
        assert depth<45,(a,b,l,h,depth)
        if b-a>h-l:
            m=(a+b)/2
            box(a,m,l,h,depth+1);box(m,b,l,h,depth+1)
        else:
            m=(l+h)/2
            box(a,b,l,m,depth+1);box(a,b,m,h,depth+1)
        count['splits']+=1
        count['depth']=max(count['depth'],depth+1)
    for a,b in [(0,Q(1,100)),(Q(1,100),1)]:
        for u,v in [(0,Q(32,100)),(Q(32,100),Q(1,2))]:
            box(Q(a),Q(b),Q(u),Q(v))
    assert count['splits']+4==count['outside']+count['BKS']+count['IMCF']
    print(dict(count),'quadratic',target.str(10),'linear',lin.str(10),'mass share',share.sqrt().str(10))
    for zb,c in [(2,529),(200,500),(600,485),(1800,447),(3000,419),(4200,395),(5400,375),(6600,358),(7800,343),(9000,336),(10000,328)]:
        val=r(c,1000)
        assert val<lin or (1+r(zb,10000))*val+val**2/4<target
    print('all 11 legacy displayed charge strips covered')
print('Host',"worker",'FLINT',flint.__FLINT_VERSION__,'python-flint',flint.__version__)
for bits in [256,512]:
    ctx.prec=bits;t=time.monotonic()
    verify()
    print('DOMAIN PASS',bits,'seconds %.3f'%(time.monotonic()-t),flush=True)
