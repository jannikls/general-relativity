"""Loss assembly at the physical poles for Maxwell and Weyl. Run in result/<bits>."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import prefix
from credit import F, CELLS, ball, pref, up
from flint import arb,ctx
import math,bisect,sys,os
assert ctx.prec in (256,512)
P=arb.pi()
def lo(x):return x.lower()
def hi(x):return x.upper()
def H(x,y):return x.union(y)
def load():
    with open('matter.txt') as f:
        header=next(f).split()
        assert header[0]=='FLINT' and header[3:]==[str(ctx.prec),'workers','2']
        rows=[tuple(map(int,l.split())) for l in f]
    with open("extra.txt") as f:
        assert next(f).split()==header
        extra=[tuple(map(int,l.split())) for l in f]
    assert len(extra)==143 and all(r[:6]==s[:6] for r,s in zip(rows,extra))
    rows[:143]=extra
    grids=[]
    for j in (0,2,4):
        grid=sorted(set(r[j] for r in rows)|set(r[j+1] for r in rows))
        grids.append(grid)
    k,m,t=grids
    assert (len(k),len(m),len(t))==(36,12,14)
    assert (k[0],k[-1],m[:2],t[0],t[-1])==(0,1000,[0,15],-115,440)
    rt={}
    for i,ka in enumerate(k[:-1]):
        for j,ma in enumerate(m[:-1]):
            for h,ta in enumerate(t[:-1]):
                r=rows[len(rt)]
                assert r[:6]==(ka,k[i+1],ma,m[j+1],ta,t[h+1])
                assert 50<=r[7]<=150
                rt[i,j,h]=r[6]
    assert len(rt)==len(rows)
    return k,m,t,rt
kg,mg,tg,rates=load()
wrates=rates.copy()
with open("weyl.txt") as f:
    assert next(f).split()[3:]==[str(ctx.prec),"workers","2"]
    for i,ka in enumerate(kg[:-1]):
        for j in range(1,len(mg)-1):
            for h,ta in enumerate(tg[:-1]):
                if ta>230:continue
                r=tuple(map(int,next(f).split()))
                assert r[:6]==(ka,kg[i+1],mg[j],mg[j+1],ta,tg[h+1])
                wrates[i,j,h]=max(wrates[i,j,h],r[6])
    assert not f.read()
assert min(rates[i,0,h] for i in range(len(kg)-1) for h in (3,4,5))>200000
def cuts(grid):
    r=[arb(z)/1000 for z in grid]
    return [hi(v) for v in r[1:]],[lo(v) for v in r[:-1]]
kc,tc=cuts(kg),cuts(tg)
def hit(c,l,u):
    return range(bisect.bisect_left(c[0],lo(l)),bisect.bisect_right(c[1],hi(u)))
def rate(k0,k1,j,tau,rt):
    if not (tau>arb(tg[0])/1000 and tau<arb(tg[-1])/1000):return 0
    v=min((rt[i,j,h] for i in hit(kc,k0,k1) for h in hit(tc,tau,tau)),default=0)
    return v if 0<v<99000000 else 0
def thermal(t,S):
    l=max(arb(0),lo(abs(t)));u=hi(abs(t))
    bos=hi(l/(2*P*l).expm1()) if l>0 else hi(1/(2*P))
    if S==2:
        return bos,hi(l/(2*(P*l).sinh())) if l>0 else hi(1/(2*P))
    return min(bos,hi(arb(45)/1000),hi(u/(1+(2*P*l).exp()))),hi(u/(2*(P*l).cosh()))
# Lower bound supplied in units Q+1/4. The extra summand in the numerator covers fermions.
def barrier(q,w,s,m,a,b,d,cap):
    c=2*m*(b*w if m<0 else arb(0))
    B=lo(q-2*s*s+c-(15+b*b)*w*w/2)
    if not B>arb(9)/4:return cap
    v=lo(B.sqrt());z=hi(w*d)
    p=hi(arb(1).exp()*z/(4*v))
    if not 0<p<1:return cap
    # (exp(2X)+1)/M times exp(-pi|t|)/(2pi), <= 2 exp((6pi+d)w) / (2pi * barrier)
    val=hi(((6*P*w+z)+2*v*p.log()).exp()*(2*v+1)/((2*v-1)*(1-1/(v*v)).sqrt()*P))
    return min(val,cap)
def vertical(E,M,w0,w1,s,m,a,b,d0,d1,cap):
    end=hi(M/(16*d0))
    if w1 is not None:end=min(end,w1)
    if end<w0:return arb(0)
    x=w0;v=arb(0)
    while True:
        y=min(end,hi(x*arb(115)/100))
        v=max(v,barrier(E*(x*d0).sqrt(),y,s,m,a,b,d1,cap))
        if y>=end or v>=cap:return v
        x=y
# Use exact rational M edges; each [M,M'] lies in one closed inverse-energy strip.
grid=[]
for j in reversed(range(len(mg)-1)):
    x=F(1000,mg[j+1]); y=F(1000,mg[j]) if j else F(1600)
    n=math.ceil(math.log(float(y/x))/math.log(1.09))
    for k in range(n):
        grid.append((j,x if not k else F(float(x)*(float(y/x)**(k/n)))))
grid.append((-1,F(1600)))
assert all(x<y and F(mg[j],1000)<=1/y<=1/x<=F(mg[j+1],1000) for (j,x),(_,y) in zip(grid,grid[1:]))
M=[ball(x) for j,x in grid];E=[x*x.sqrt() for x in M]
sqM=[x.sqrt() for x in M];inv=[1/x for x in M]
assert E[-1]==64000
Q=[arb(i) for i in range(1,21)]+[arb(20)*arb(6)**i/5**i for i in range(1,32)]+[arb(6400)]
assert all(x<y for x,y in zip(Q,Q[1:]))
def abel(bounds,masses):
    v=arb(0);c=arb(0);cost=[];vs=[]
    for b,a in reversed(list(zip(bounds,masses))):
        z=max(v,b);c+=(z-v)*a;v=z;cost.append(hi(c));vs.append(v)
    return vs[::-1],cost[::-1]
def heat(Q,s,m,b,c):
    return hi(arb(1).exp()/4*(Q+max(arb(0),hi(4*m*c)) + arb('.4732')*b))
def infrared(a,b,x,y,s,m,d0,d1,cap):
    # omega <= 1/2
    w=min(arb(1)/2,hi(y/(a*a))) if a>0 else arb(1)/2
    v=[cap]+[barrier(q,w,s,m,a,b,d1,cap) for q in Q[:-1]]
    mass=[heat(b*q,s,m,b,b*b*w) for q in Q]
    return hi(prefix.reduce(a,b,x,y,m,Q,*abel(v,mass))+arb('1e-22'))
def bulk(a,b,x,y,s,m,t,d0,d1,cap,ts,w0,w1):
    e0=lo(a/(4*(y*d1).sqrt()));e1=hi(1/(4*(w0*d0).sqrt()))
    X=lo(P*(4*w0+t))
    assert X>4 and abs(t)<40 and w0>=arb(1)/2
    v=[cap]
    for j in range(len(M)-1):
        k=lo((e0*sqM[j]).sqrt());k1=hi((e1*sqM[j+1]).sqrt())
        z=arb(0)
        if k<=1:
            tau=t*H(inv[j+1],inv[j])
            r=rate(k,k1,grid[j][0],tau,wrates if s<1 else rates)
            z=cap
            if r>0:
                rate0=arb(r)/10**6
                dif=max(arb(0),lo(X-rate0*M[j+1]))
                z=min(cap,hi(ts*(-rate0*M[j]).exp()*(1+(-2*dif).exp())/(1-(-2*X).exp())))
        if k1>=1 and z<cap:
            z=max(z,vertical(E[j],M[j+1],w0,w1,s,m,a,b,d0,d1,cap))
        v.append(z)
    mass=[heat(q*(y*d1).sqrt(),s,m,b,y) for q in E]
    vs,cost=abel(v,mass)
    return hi(prefix.reduce(a,b,x,y,m,E,vs,cost,(y*d1).sqrt())+arb('1e-25'))
def band(a,b,x,y,S,sign):
    s=arb(S)/2;m=s*sign
    d0=lo((1-b*b).sqrt());d1=hi((1-a*a).sqrt())
    d=H(d0,d1)
    t=(2*H(x,y)/(1+d)-m*H(a,b))/d
    cap,ts=thermal(t,S)
    w0=max(arb(0),lo(x/(b*b)));w1=hi(y/(a*a)) if a>0 else None
    z=arb(0)
    if w0<=arb(1)/2:z=infrared(a,b,x,y,s,m,d0,d1,cap)
    if w1 is None or w1>=arb(1)/2:
        z=max(z,bulk(a,b,x,y,s,m,t,d0,d1,cap,ts,max(arb(1)/2,w0),w1))
    return z
def mesh():
    return [arb(k)/100 for k in range(101)]+[arb(k)/40 for k in range(41,81)]+[arb(k)/10 for k in range(21,31)]+[arb(k) for k in (4,5,7,10,15,20,25,30)]
def solve(i,l,r,S):
    assert r<=F(12,37) or (S==1 and r<=F(52,100))
    a,b=map(ball,(l,r));u=mesh()
    vals=[]
    for sign in [1,-1]:
        t=sum(((y-x)*band(a,b,x,y,S,sign) for x,y in zip(u,u[1:])),arb(0))
        vals.append(up((t+arb('1e-24'))*pref(b)))
    print(i,l,r,S,*vals,sum(vals),flush=True)
if __name__=='__main__':
    A=CELLS+[(F(i,200),F(i+1,200)) for i in range(64,104)]
    for i,(l,r) in enumerate(A):
        if len(sys.argv)>1 and i not in map(int,sys.argv[1:]):continue
        for S in ([1,2] if i<65 else [1]):solve(i,l,r,S)
