"""Independent signed-complement calculation. Run from angular/BITS.
All table selection is inclusive, with explicit outward cuts.
"""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import bisect,os,math
from flint import arb,ctx
ctx.prec=int(os.environ['BITS'])
assert ctx.prec in (256,512)
P=arb.pi()
def lo(x):return x.lower()
def hi(x):return x.upper()
def H(x,y):return x.union(y)
def rat(x):return arb(x.numerator)/x.denominator
def exp(x):return x.exp()
dmin=arb(35)/37
amax=arb(12)/37
cap=hi(1/(2*P))
def thermal(t):
    s=lo(abs(t))
    if not s>0:return cap,cap
    return hi(s/((2*P*s).exp()-1)),hi(s/(2*(P*s).sinh()))
# Common nominal cuts. Inflate reconstructed kappa edges by much more than
# a midpoint rounding at either precision. Tau cell 12 ends at 0.44.
kp=[arb(0)]+[((arb(100).log()*i/33).exp()/100) for i in range(33)]+[arb(1)]
mm=[arb(x)/1000 for x in (0,17,25,36,50,69,87,109,122,137,154,173,194,218,245)]
tt=[arb(-75+40*j)/1000 for j in range(13)]+[arb(44)/100]
def cuts(grid):
    return [lo(z-arb('1e-14')) for z in grid[1:]],[hi(z+arb('1e-14')) for z in grid[:-1]]
# First possibly intersecting cell from end UPPER cuts, last from start LOWER.
def edges(grid):
    return [hi(z+arb('1e-14')) for z in grid[1:]],[lo(z-arb('1e-14')) for z in grid[:-1]]
ke,me,te=map(edges,(kp,mm,tt))
rates={}
for j,file in enumerate(('rates','ratesb')):
    with open('../../'+str(ctx.prec)+'/'+file+'.txt') as f:
        hs=list(map(arb,next(f).split(':')[1].split()))
        assert len(hs)==35 and all(abs(x-y)<arb('1e-14') for x,y in zip(hs,kp))
        for line in f:
            i,m,t,r,h,_=line.split()
            i,m,t,h=int(i),int(m)+7*j,int(t),int(h)
            assert (i,m,t) not in rates and 0<=i<34 and 0<=m<14 and 0<=t<13
            assert (r=='99' and h==0) or (50<=h<=(145 if i==0 else 240))
            # 99 marks an empty physical box. Never use as a stand-alone rate.
            rates[i,m,t]=arb(0) if i==0 and j==1 else lo(arb(r)-arb('1e-8'))
assert len(rates)==6188
assert min(rates[i,0,t] for i in range(34) for t in range(13))>arb('.17')
def hit(c,l,u):
    return range(bisect.bisect_left(c[0],lo(l)),bisect.bisect_right(c[1],hi(u)))
def contour(k,k1,il,iu,tau):
    if not (tau>tt[0] and tau<tt[-1] and iu<mm[-1]):return arb(0)
    # Empty cut sets correspond to impossible parameter regions.
    return min((rates[i,m,t] for i in hit(ke,k,k1) for m in hit(me,il,iu) for t in hit(te,tau,tau)),default=arb(0))
def external(L2,w,c):
    B=lo(L2-8-4*c-(15+amax*amax)*w*w/2)
    if not B>arb(25)/4:return cap
    b=lo(B.sqrt())
    l=hi(arb(1).exp()*w/(4*b))
    if not l<1:return cap
    z=((6*P+1)*w+2*b*l.log()).exp()
    return min(cap,hi(z*(2*b+3)*(2*b+1)/((2*b-3)*(2*b-1)*(1-4/(b*b)).sqrt()*2*P)))
def vertical(E,F,w0,w1,b,A,ht):
    # k^2>1 implies omega*d < M/16
    end=hi(F/(16*dmin)) # F is the right M endpoint
    if w1 is not None:end=min(end,hi(w1))
    if end<=w0:return arb(0)
    n=1+int(9*float((end/w0).log()))
    ratio=(end/w0)**(arb(1)/n)
    x=w0;v=arb(0)
    for i in range(n):
        y=end if i==n-1 else hi(x*ratio)
        c=hi(b*y)
        l2=lo(E*(x*dmin).sqrt()+arb(9)/4-c*c-(0 if A else 8*c))
        v=max(v,external(l2,y,c))
        if v>=ht:return ht
        x=y
    return v
def abel(bounds,masses):
    # v[i] valid through edge i, or for the remaining finite bands if larger.
    v=list(bounds)
    for j in reversed(range(len(v)-1)):v[j]=max(v[j],v[j+1])
    s=arb(0)
    cost=[None]*len(v)
    for j in reversed(range(len(v))):
        s+=(v[j]-(v[j+1] if j+1<len(v) else arb(0)))*masses[j]
        cost[j]=hi(s)
    return v,cost
# Exact dyadic cuts chosen by binary64 proposals.
es=[8.3*1.09**k for k in range(15)]
es+=[es[-1]*1.16**(1.5*k) for k in range(1,34)]
EB=list(map(arb,es))
assert 43000<EB[-1]<43100
M=[e**(arb(2)/3) for e in EB]
roots=[z.sqrt() for z in M]
mi=[1/z for z in M]
qs=[arb(6*1.12**k) for k in range(60)]
assert 4800<qs[-1]<4810
def infrared(a,b,top,A):
    w=min(arb(1),hi(top/(a*a))) if a>0 else arb(1)
    c=hi(b*w)
    aa=H(a,b);d=(1-aa*aa).sqrt()
    t=(2*H(arb(0),top)/(1+d)-(2 if A else -2)*aa)/d
    ht,_=thermal(t)
    L=[ht]+[min(ht,external(lo(q-c*c-(0 if A else 8*c)+arb(1)/4),w,c)) for q in qs[:-1]]
    mass=[]
    for q in qs:
        X=q-arb(15)/4+(8*c if A else 0)
        mass.append(hi(b/4*(X+arb('.4732'))*arb(1).exp()))
    return hi(abel(L,mass)[1][0]+arb('1e-23'))
Xtab=[list(map(float,l.split())) for s in ('A','B') for l in open('exc'+s+'0.txt')]
assert len(Xtab)==733 and all(len(r)==35 for r in Xtab)
assert all(x[0]<x[1] and x[1]==y[0] for x,y in zip(Xtab,Xtab[1:]))
starts=[x[0] for x in Xtab]
def excited(a,b,x,y,skip,v,cost):
    if not a>0:return cost[0]
    # Decimal grid to 6 places. Require a widened hull inside the table.
    L=float(lo(x/b))-1e-8;U=float(hi(y/a))+1e-8
    if L<starts[0] or U>Xtab[-1][1]:return cost[0]
    rows=Xtab[bisect.bisect_right(starts,L)-1:bisect.bisect_right(starts,U)]
    best=cost[0];acc=arb(0)
    for j in range(17):
        q=arb(min(r[2+2*j] for r in rows))-arb('0.00001')
        assert q>2
        n=lo((q-2)*a-6*y)
        k=bisect.bisect_left(EB,lo(n/y.sqrt())) if n>0 else 0
        if k==len(EB):return min(best,hi(acc))
        best=min(best,hi(acc+cost[k]))
        if j<16 and (j!=0 or not skip):
            g=arb(max(r[3+2*j] for r in rows))+arb('0.00001')
            acc+=y*g*v[k]
    return best
def band(a,b,x,y,A,skip=False,split=False,details=False):
    aa,uu=H(a,b),H(x,y);d=(1-aa*aa).sqrt()
    t=(2*uu/(1+d)-(2 if A else -2)*aa)/d
    ht,ts=thermal(t)
    w0=arb(1) if split else lo(x/(b*b))
    w1=hi(y/(a*a)) if a>0 else None
    assert w0>arb('.189') and abs(t)<34 and y<31
    e0=lo(a/(4*y.sqrt()))
    e1=hi(1/(4*(w0*dmin).sqrt()))
    X=lo(P*(4*w0+t))
    v=[ht]
    for j in range(len(EB)-1):
        k=lo((e0*roots[j]).sqrt());k1=hi((e1*roots[j+1]).sqrt())
        z=arb(0)
        if k<=1:
            tau=t*H(mi[j+1],mi[j])
            r=contour(k,k1,mi[j+1],mi[j],tau)
            z=ht
            if r>0 and X>arb('.3') and r<99-arb('.0001'):
                # X-G >= r*M. Apply monotonicity of cosh on [0,infinity).
                dif=max(arb(0),lo(X-r*M[j+1]))
                z=min(ht,hi(ts*(-r*M[j]).exp()*(1+(-2*dif).exp())/(1-(-2*X).exp())))
        if k1>=1 and z<ht:
            z=max(z,vertical(EB[j],M[j+1],w0,w1,b,A,ht))
        v.append(z)
    sy=y.sqrt();sd=(1-a*a)**(arb(1)/4)
    mass=[]
    for E in EB:
        # Chernoff parameter 1/X. Negative offset discarded only on the split panel.
        X=E*sd/2+(4*sy if A else 0)-7*a/(8*sy)
        assert X>0
        mass.append(hi((sy*X+arb('.2366')*b)*arb(1).exp()/2))
    v,cost=abel(v,mass)
    if details:return v
    total=excited(a,b,x,y,skip,v,cost) if A and not split else cost[0]
    return hi(total+arb('1e-46'))
def low(a,b,A):
    top=arb(1)/50
    v=infrared(a,b,top,A)
    if not top<a*a:v=max(v,band(a,b,arb(0),top,A,split=True))
    return hi(v*top)
