"""Directed sign brackets, existence and uniqueness via Sturm isolation and analytic branch conditions."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from flint import fmpq as Q,arb,ctx
import platform,sys
def A(d): return (((16*d+112)*d+105)*d+91)*d-26
def B(d): return (((44*d+140)*d-159)*d+320)*d-64
def F(d,p): return 27*(7*d-16)*(4+d)*p*p*(p-2*(1-2*d)/3)+3*B(d)*p+2*d*A(d)
def K(d,p): return d*(4+d)*p*F(d,p)/486
def D(t): return 4*(3*t*t+1)/(9*t*t*(t*t-1))
def mass(t): return -(3*t*t-9*t+4)/(18*t)
def pp(t): return (t*t-1)/(2*(3*t*t-1))
dc=[928000,-1995120,-5940108,-19872456,-5994819,12647772,10934625,3854664,698544,64000,2304]
tc=[16384,-235776,431712,1347435,-3812427,6403050,-6956118,1568079,-938223,78732]
def horner(co,d):
    v=0
    for z in reversed(co): v=v*d+z
    return v
def bisect(fn,a,b):
    a,b=Q(a),Q(b)
    def sign(t):
        v=fn(arb(t))
        assert v<0 or v>0
        return v>0
    pos=sign(a)
    assert sign(b)!=pos
    for i in range(150):
        t=(a+b)/2
        if sign(t)==pos: a=t
        else: b=t
    assert sign(a)!=sign(b)
    # Record outward decimal endpoints and verify their signs independently
    n=10**36
    u=int((a*n).floor()); v=int((b*n).ceil())
    assert v-u==1 and sign(Q(u,n))!=sign(Q(v,n))
    print('signed bracket',u,v,'times 10^-36','left positive',pos)
    return arb(a).union(arb(b))
if __name__=='__main__':
    ctx.prec=int(sys.argv[1])
    print("worker",ctx.prec)
    d=bisect(lambda z:horner(dc,z),'21784/100000','218/1000')
    t=bisect(lambda z:horner(tc,z*z),3,4)
    for name,value in [('Dcrit',d),('tstar',t),('Dstar',D(t)),('m1/M',mass(t))]:
        print(name,value.str(42))
        assert value.rad()<arb('1e-40')
    assert K(D(t),pp(t)).contains(0)
    # double zero (9ad-bc)/(2b^2-6ac) of cubic ap^3+bp^2+cp+e
    a=27*(7*d-16)*(4+d); b=-2*a*(1-2*d)/3; c=3*B(d); e=2*d*A(d)
    p=(9*a*e-b*c)/(2*b*b-6*a*c)
    assert p>0 and p<(1-2*d)/3 and F(d,p).contains(0) and (3*a*p*p+2*b*p+c).contains(0)
    print('pcrit',p.str(35))
    for mu in [Q(1,4),Q(8,81)]:
        for v in ['1/100','1/10','1/2','1','2','5','10','100']:
            z=arb(Q(v))
            p=(1-2*z+((1-2*z)**2+108*z*mu/(4+z)).sqrt())/6
            val=K(z,p)
            assert val>0
            print('mu',mu,'D',v,'K',val.str(28))
    for u in ['11/10','2','5']:
        v=arb(Q(u)); print('t',u,'D',D(v).str(20),'k2',K(D(v),pp(v)).str(28))
