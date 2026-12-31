"""Independent polar integral on same-host 256-bit products. No code imports from the certificate."""
from flint import ctx,arb as R
import sys,array,hashlib
from pathlib import Path
ctx.prec=168
def ok(c,*a):
    if not c:raise ArithmeticError(a)
def show(n,x):print(n,x.str(16))
src=Path(sys.argv[1])
def product(name):
    h=hashlib.sha256()
    with (src/name).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    print(name,h.hexdigest())
    ok(h.hexdigest()+'  '+name in (src/'out/256.products').read_text())
    return src/name
grid=array.array('q')
with product('grid256').open('rb') as f:grid.fromfile(f,144*400)
raw=list(map(int,product('ratesK256').read_text().split()))
pi=R.pi();h0=1/(2*pi);V=1/(4*pi*pi);gam=R('.001')
one=R(1);mu=R('1e-6')
ok(4*(1-(pi/208).cos())>R('.0001') and len(raw)==11616)
edges=[-R('1.5')*(pi*i/144).cos() for i in range(145)]
energies=[8-20*(pi*i/400).cos() for i in range(401)]
C=list(map(int,'62000 23000 7500 2250 580 120 26 52 84 120 154 188 222 256 295 330 370 415 470 545'.split()))
def thermal(t):
    if not t>mu:return h0
    return t/((2*pi*t).exp()-1)
def pref(t):
    if not t>mu:return h0
    return t/(2*(pi*t).sinh())
def choose(opts):return min(opts,key=float)
def table(l,r):
    a=l*l-R('.03');b=r*r+R('.03')
    t0=a if a>0 else R(0)
    th=thermal(t0)
    J=[i for i in range(144) if not(edges[i]>b or edges[i+1]<a)]
    columns=[min(grid[400*j+i] for j in J) for i in range(400)]
    def floor(x,y):
        if not (l>R('.109') and b<R('1.5')):return -th
        lo=next(i for i in range(400) if not energies[i+1]<x)
        hi=next(i for i in range(401) if energies[i]>y) if y<28 else 400
        v=R(min(columns[lo:hi]))/2**32
        cost=max(C[i] for i in range(20) if not (x>2*(i-5) or y<2*(i-6)))
        f=v*pref(b if v>0 else t0)
        if not f<5:f=R(5) if f>5 else f.lower()
        f-=R('.000012001')+R('9.2')*cost*R('1.001e-8')/l
        return max(f.lower(),-th.upper())
    return floor
def mass(b,e,nu=0,adverse=False,single=False):
    # Choose a rationally specified heat time, not the package's optimizer.
    u=e+8*b
    if not nu:s=1/u if u>R('.15') else R(7)
    else:
        eta=R('.28')
        s=(1+(1+nu**2*b*mu*u/eta).sqrt())/(2*u)
        if s>7:s=R(7)
    ok(s<10 and s>0 and nu<4000)
    H=2*s*nu*b*R('1.00001e-6') if adverse else R(0)
    ok(H<1)
    w=(R('1.00001')*(8*s*(2*s*b).sqrt()+2*nu*b*(2*s*b).sqrt())*gam+R('.00002'))/(1-H).sqrt()
    m=1+R(4).log()*(((w*w/4).exp()*(1+pi.sqrt()*w)/(1-H))-1)
    val=R('1.001')*m*b*(s*(e+R('8.000001')*b)).exp()/(2*s)
    if not single:val*=1+(-16*s*b).exp()
    if nu:val*=(nu**2*b*R('1.00001e-6')/(4*s*eta)).exp()/(1-eta).sqrt()
    return val
def outside(b,e,width):
    nu=R(1950)/(b*(e+8*b+1)).sqrt()
    if nu>3500:nu=R(3500)
    return h0*(-nu*(width-mu)).exp()*(mass(b,e,nu)+mass(b,e,nu,True))
def low(l,r):
    get=table(l,r)
    credit=R(0)
    if l>R('.109'):
        f=get(-6*r-R('.1'),-6*l+R('.1'))
        if f>0:
            cutoff=R('.1');c1=R(0)
            for i in range(100):
                nxt=cutoff*R('1.15')
                c1+=(1/cutoff**2-1/nxt**2)*mass(r,nxt-6*l,single=True);cutoff=nxt
            ok(cutoff>10000)
            c1+=2*r*(1+10*r/cutoff).exp()/cutoff
            c2=mass(r,R('.1')-6*l,single=True)
            defect=c1.sqrt()*(R('.0084401')+R('.0000146')/l)+c2.sqrt()*(R('.00283')*r+R('.0000026'))/R('.03')
            x=R(2).sqrt()*l*R('.999999999')-defect-R('1e-9')
            if x>0:credit=x*x*f
    # Lower spectrum, including a full cost below -11.
    cut=R(28);level=R(0);bill=outside(r,cut,R('.03'))
    for i in range(27,-12,-1):
        loss=-get(R(i),cut)
        if loss>level:bill+=(loss-level)*mass(r,cut);level=loss
        cut=R(i)
    bill+=h0*mass(r,cut)
    return credit,bill
# Only first radial strip used. Work above M=9.2 with a finer high-energy staircase.
mesh=list(map(R,'9.2 9.4 9.6 9.8 10 10.25 10.5 10.75 11 11.25 11.5 11.75 12 12.5 13 13.5 14 14.5 15 15.5 16 17 18 19 20 21 22 24 26 28 31 35 40 46 55 65 75 110 160 260'.split()))
def heated(lo,hi,e):
    return 10*h0*(-6*lo*lo*R('.999999')).exp()*mass(hi,e,R(6))
def upper(l,r):
    # All l have denominator 200 or 10. Off-grid comparisons avoid interval ties.
    heights=[];price=R(0);prev=R(0)
    if l>R('1.199'):heights.append(heated(l,r,mesh[-1]**R('1.5')))
    if l>=4:return heights[0]
    for i in range(len(mesh)-2,-1,-1):
        m,n=mesh[i:i+2];e=n**R('1.5');radius=m/100
        x=l*l-radius-mu;y=r*r+radius+mu
        first=x if x>0 else R(0)
        cost=thermal(first)
        if y<m*R('.44'):
            lo=x/(n if x>0 else m)
            rate=R(min(raw[j+44] for j in range(-44,44) if not (lo>R(j+1)/100 or y/m<R(j)/100)))/10000
            z=pref(first)*(-rate*(m if rate>0 else n)).exp()*R('1.000002')
            if z<cost:cost=z
        cost=cost.upper()
        if cost>prev:
            price+=(cost-prev)*mass(r,e);prev=cost
        price+=outside(r,e,radius)
        if l>R('1.199'):heights.append(price+heated(l,r,m**R('1.5')))
    return choose(heights) if heights else price
win=R(0);cost1=R(0);cost2=R(0)
for i in range(240):
    l=R(i)/200;r=R(i+1)/200
    g,c=low(l,r)
    win+=2*l*(r-l)*V*g
    cost1+=2*r*(r-l)*V*c
    cost2+=2*r*(r-l)*V*upper(l,r)
show("gain",win);show("loss low b<1.2",cost1);show("loss high b<1.2",cost2)
extra=R(0)
for start,end,den in [(240,800,200),(40,400,10)]:
    for i in range(start,end):
        l=R(i)/den;r=R(i+1)/den
        extra+=2*r*(r-l)*V*upper(l,r)
show("b>=1.2 through 40",extra)
# M>=260 can be charged uniformly at exp(-.3M), heat time 1/(2E+8b)
# gives two-spin mass <=8 b(2E+8b) up to 2E. Subsequent doublings cost < first.
tail=V*40**2*16*40*(2*R(260)**R('1.5')+320)*(-R(78)).exp()
show("high remainder",tail)
net=win-cost1-cost2-extra-tail
show("alternate outer before common",net)
ok(net>R('.0056'),net)
print('PASS')
