"""Directed analytic majorants. All displays rounded, assertions compare balls."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
from flint import ctx,arb,fmpq
import sys,flint
ctx.prec=int(sys.argv[1])
ctx.threads=1
def r(p,q=1):return arb(fmpq(p,q))
def show(x):return x.str(15)
D,A=r(1,200),r(107,20000)
B=1-D**2-A**2
Q=B.sqrt()
print('bits',ctx.prec,'flint',flint.__version__,'Q2_floor',show(B),'Q_floor',show(Q))
assert B>r(99994,100000) and Q>r(99997,100000)
def s(l):return (9+4*B*(l-1)*(l+2)).sqrt()
def real(l,N):
    # independent bounds at left & right endpoint, no rectangular wrapping in q
    v=u=arb(0)
    for j in range(N):
        lo,hi=r(j,N),r(j+1,N)
        m=(l-1)*(l+2)
        b=s(l)
        mu=m+(9-b)*(hi if l<=4 else lo)-8*B*lo**2
        w=hi*(mu.sqrt()+A*l*hi)
        h=min(b-3+8*B*lo,b+3-8*hi)
        k=min(b+3-4*hi,b-3+4*B*lo)/4
        v=max(v,(A*(2*w+9*hi+40*hi**2)/h).upper())
        u=max(u,(A*((w+3*hi)/(2*Q)+5*hi**2+3*hi)/k).upper())
    return v,u
def tail(l):
    # s>=s(l), mu<=s²/(4Q²), 2Q|m|<=s.
    b=s(l)
    return A*((1+A)*b+49)/(b-5),A*((1+A)*b+38)/(b-3)
assert s(3)>r(6999,1000)
print('coarse all m>=3',*[show(x) for x in tail(3)])
assert max(tail(3))<r(15,100)
for m,cap in zip([3,4,5,8,20,100],['.1420','.0741','.0514','.0285','.0131','.0068']):
    # cover a continuous infinite suffix by tail, sharpen only its first labels
    j=m
    v=u=r(0)
    while max(tail(j))>=arb(cap):
        x,y=real(j,2048)
        v=max(v,x);u=max(u,y)
        j+=1
        assert j<=120
    x,y=tail(j)
    bound=max(v,u,x,y)
    print('real from',m,'analytic tail starts',j,'computed v,u',show(v),show(u),'tail',show(max(x,y)),'bound',show(bound),'target',cap)
    assert bound<arb(cap)
# low labels: mu2<=4+(9-s2)^2/(32B), dipole mu<=12t
assert s(2)>r(4999,1000) and s(2)+3>8*B and 8*B>arb('7.999')
assert 4+(9-s(2))**2/(32*B)<5
for C in (10,20,30,60):
    w=2*A+arb(5).sqrt()
    f=r(107,100)*(1+C*D)/C
    v2=f*(2*w+49)/arb('7.999')
    vp=A*(2*w+49)/(s(2)-3)
    v1=A*(2*(2*A+arb(12).sqrt())+49)/(8*B)
    u=A*((w+3)/(2*Q)+8)*4/(s(2)-3)
    print('low C',C,'minus2 plus2 dipole k',*[show(z) for z in (v2,vp,v1,u)])
    if C==30: assert max(v2,vp,v1,u)<arb('.275')
# No turning point. u=1/(1+eta²). Include infinite end by closure.
N=4096
for m,targets in zip([3,4,5,8,20],[
    ['.610','.725','.922'],['.445','.525','.659'],['.352','.415','.519'],
    ['.218','.256','.320'],['.087','.102','.127']]):
    b=s(m)
    e=[r(0)]*3; ratio=[r(0)]*3
    for j in range(N):
        l,t=r(j,N),r(j+1,N)
        R=t.sqrt()
        hm,hp=b+3-8*t,b-3+8*B*l
        km,kp=(b-3+4*B*l)/4,(b+3-4*t)/4
        root=(hm*km).sqrt()
        for i,W in enumerate([r(1,10),r(1,4),r(1,2)]):
            tau=A*(W+3*(1+A)*R)
            loss=(1+A)**2*max((2*tau+A*(40*t+3*R))/min(hm,hp),(tau/(2*Q)+A*(5*t+3*R))/min(km,kp))
            assert 0<loss<1 and root>0
            phase=3*(t*(1-l)+D*D*t*t).sqrt()+2*W
            ratio[i]=max(ratio[i],(phase/((1-loss)*root)).upper())
            e[i]=max(e[i],loss.upper())
    for i,cap in enumerate(targets):
        print('vertical from',m,'W',('.1','.25','.5')[i],'eps',show(e[i]),'ratio',show(ratio[i]),'target',cap)
        assert ratio[i]<arb(cap)
print('barrier PASS')
