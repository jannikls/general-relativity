"""Independent re-integration. No project imports. Inputs are enclosure exports
(D, angular brackets and rate grid), not the supplied charges or ledger.
Reconstruct maximal stair measures directly in increasing energy order."""
import sys, csv, math, re, itertools
from fractions import Fraction as Q
from pathlib import Path
from bisect import bisect_left as first,bisect_right as past
from flint import ctx,arb as R
ctx.prec=int(sys.argv[1])
raw=Path(sys.argv[2])
angular=raw/'angular'/str(ctx.prec)
def require(cond,*why):
    if not cond: raise ArithmeticError(why)
def rr(q):return R(q.numerator)/q.denominator
def read(name):return (angular/(name+'.txt')).read_text().splitlines()
def table(names):return [list(map(Q,line.split())) for s in names.split() for line in read(s)]
ground=table('ang0 angx0')
exc=table('excA0 excB0')
for g,n,start,end in [(ground,747,Q(1,5),40),(exc,733,Q('.55'),Q('12.43468'))]:
    require(len(g)==n and g[0][0]==start and g[-1][1]==end)
    require(all(row[1]>row[0] for row in g) and all(a[1]==b[0] for a,b in zip(g,g[1:])))
    # Check that the conversion to binary64 center in the excited bound still encloses both cuts.
    for l,h,*_ in g:
        c=((rr(l)+rr(h))/2).mid()
        D=max((rr(h)-c).upper(),(c-rr(l)).upper())
        if g is exc: require(R(float(c),D).contains(rr(l)) and R(float(c),D).contains(rr(h)),l,h)
print(ctx.prec,'angular joins, excited center radii OK')
pi=R.pi(); exp1=R(1).exp(); amin=R(35)/37; amax=R(12)/37
def norm(a):return ((1+a*a)**3/(1-a*a)).sqrt()/(2*pi**2)
# Raw rates are indexed by (kappa, inverse energy, tau).
kcuts=[R(0)]+[R(100)**(R(j)/33-1) for j in range(34)]
mcuts=[R(i)/1000 for i in [0,17,25,36,50,69,87,109,122,137,154,173,194,218,245]]
tcuts=[R(i)/1000 for i in range(-75,406,40)]+[R(44)/100]
def hit(grid,l,h):
    return range(first(grid,l.lower()-R('1e-14'),1)-1,past(grid,h.upper()+R('1e-14'),0,len(grid)-1))
boxes={};excluded=0
for offset,stem in ((0,'rates'),(7,'ratesb')):
    lines=(raw/str(ctx.prec)/(stem+'.txt')).read_text().splitlines()
    require(len(lines)==3095)
    hdr=lines[0].split()[2:]
    require(len(hdr)==35 and all(abs(R(v)-w)<R('1e-14') for v,w in zip(hdr,kcuts)))
    for line in lines[1:]:
        a,b,c,val,H,_=line.split(); i,j,k=int(a),int(b)+offset,int(c)
        require((i,j,k) not in boxes and 0<=i<34 and 0<=j<14 and 0<=k<13)
        if val=='99':
            excluded+=1
            require(i>0 and (R(4)/35/(16*kcuts[i]**4)+24*mcuts[j+1]/37)/amin<tcuts[k])
        else: require(50<=int(H)<= (150 if i==0 else 240))
        boxes[i,j,k]=R(0) if not i and j>=7 else (R(val)-R('1e-8')).lower()
require(len(boxes)==6188 and min(v for (i,j,k),v in boxes.items() if not j)>R('.17'))
print('rate exclusions justified',excluded,'min column 0',float(min(v for (i,j,k),v in boxes.items() if not j)))
# Fix the same exact dyadic energy partitions as specified by the published mesh.
E=[R(8.3*1.09**i) for i in range(15)]
pivot=float(E[-1])
E.extend(R(pivot*1.16**(3*i/2)) for i in range(1,34))
M=[x**(R(2)/3) for x in E];inv=[1/m for m in M]
qgrid=[R(6*1.12**i) for i in range(60)]
require(43000<E[-1]<43100 and 4800<qgrid[-1]<4810)
def thermal(s):
    if s<=0:return (1/(2*pi)).upper(),(1/(2*pi)).upper()
    return (s/(2*pi*s).expm1()).upper(),(s/((pi*s).exp()-(-pi*s).exp())).upper()
def barrier(base,om,c,sign,H):
    # base <= Q + 1/4. Use squared degree lower bound and log prefactor.
    b2=(base-8-(8-4*sign)*c-c*c-((15+amax**2)/2)*om**2).lower()
    if b2<=R(25)/4:return H
    b=b2.sqrt().lower()
    if 4*b<=exp1*om:return H
    logv=(6*pi+1)*om+2*b*(1+(om/(4*b)).log())
    v=(logv.exp()/(2*pi*(1-4/b**2).sqrt()))
    for t in (1,3):v*=1+2*t/(2*b-t)
    return min(H,v.upper())
def vertical(j,w,top,B,sign,H):
    stop=(M[j+1]/(16*amin)).upper()
    if top is not None:stop=min(stop,top)
    if stop<=w:return R(0)
    n=math.floor(9*float((stop/w).log()))+1
    r=(stop/w)**(R(1)/n)
    ans=R(0)
    for i in range(n):
        end=stop if i==n-1 else (w*r).upper()
        require(w<end)
        ans=max(ans,barrier(E[j]*(w*amin).sqrt()+R(9)/4,end,B*end,sign,H))
        if ans>=H:break
        w=end
    return ans
def staircase(prices,mass):
    for i in range(len(prices)-2,-1,-1):prices[i]=max(prices[i],prices[i+1])
    # Fill successive cumulative capacities. Return suffix costs for a support starting at j.
    cum=R(0);cost=[]
    for i in range(len(prices)-1,-1,-1):
        cost.append((cum+prices[i]*mass[i]).upper())
        if i:
            require(mass[i]>mass[i-1])
            cum+=prices[i]*(mass[i]-mass[i-1])
    return cost[::-1]
def freq(A,B,l,h,s,omit=False,ir=False):
    a=A.union(B);d=(1-a*a).sqrt();t=(2*l.union(h)/(1+d)-s*2*a)/d
    H,J=thermal(abs(t).lower())
    if ir:
        w=R(1) if not A>0 else min(R(1),(h/A**2).upper())
        c=B*w
        prices=[H]+[barrier(q+R(1)/4,w,c,s,H) for q in qgrid[:-1]]
        mass=[(B*exp1*(q-R(15)/4+(8*c if s==1 else 0)+R('.4732'))/4).upper() for q in qgrid]
        irfee=staircase(prices,mass)[0]+R('1e-23')
        if h<A*A:return irfee
    w=R(1) if ir else (l/B**2).lower()
    top=(h/A**2).upper() if A>0 else None
    X=(pi*(4*w+t)).lower()
    require(w>R('.189') and abs(t)<34 and h<31)
    prices=[H]
    for j in range(len(E)-1):
        kl=(M[j]/h).sqrt().sqrt()*(A.sqrt()/2)
        ku=(M[j+1]/(w*amin)).sqrt().sqrt()/2
        y=t*inv[j+1].union(inv[j])
        p=R(0)
        if kl.lower()<=1:
            p=H
            if X>R('.3') and y>tcuts[0] and y<tcuts[-1] and inv[j]<mcuts[-1]:
                rate=min((boxes[key] for key in itertools.product(hit(kcuts,kl,ku),hit(mcuts,inv[j+1],inv[j]),hit(tcuts,y,y))),default=R(0))
                if 0<rate<98:
                    distance=max(R(0),(X-rate*M[j+1]).lower())
                    p=min(H,(J*((-rate*M[j]).exp()+(-rate*M[j]-2*distance).exp())/(1-(-2*X).exp())).upper())
        if ku.upper()>=1 and p<H:
            p=max(p,vertical(j,w,top,B,s,H))
        prices.append(p)
    # Chernoff mass with the optimizable positive exponent coefficient.
    shift=(4*h if s==1 else 0)-7*A/8+R('.2366')*B
    mass=[((e*(h*(1-A**2).sqrt()).sqrt()/2+shift)*exp1/2).upper() for e in E]
    costs=staircase(prices,mass)
    fee=costs[0]
    if s==1 and A>0 and not ir:
        x0=float((l/B).lower())-1e-8;x1=float((h/A).upper())+1e-8
        if x0>=.55 and x1<=12.43468:
            window=exc[past(exstart,x0)-1:past(exstart,x1)]
            spent=R(0)
            for level in range(17):
                q=min(r[2*level+2] for r in window)-R('1e-5')
                require(q>2)
                lowest=((A*(q-2)-6*h)/h.sqrt()).lower()
                idx=first(E,lowest)
                if idx==len(E):
                    fee=min(fee,spent.upper());break
                fee=min(fee,(spent+costs[idx]).upper())
                if level<16 and (level or not omit):
                    density=max(r[2*level+3] for r in window)+R('1e-5')
                    spent+=prices[idx]*density*h
    ans=fee+R('1e-46')
    return max(irfee.upper(),ans.upper()) if ir else ans.upper()
exstart=[float(r[0]) for r in exc]
exc=[[rr(x) for x in r] for r in exc]
def side(l,h,stretch):
    count=math.ceil(math.log(float(h/l))/math.log(stretch))
    points=[l]+[(l*(h/l)**(R(i)/count)).mid() for i in range(1,count)]+[h]
    return zip(points,points[1:])
# Derive panels in units of 1/400. No pre-aggregated ledger data in the integration.
def intervals(i):
    divs=[*range(120 if i<19 else 128,240,8),*range(240,600,10),*range(600,889,16)]
    require(divs[-1]==888)
    for a,b in zip(divs,divs[1:]):
        if i>=34:
            yield Q(a,400),Q(a+b,800)
            a=(a+b)//2
        yield Q(a,400),Q(b,400)
def integer(x):
    return int((10**9*x).lower().floor().unique_fmpz())
results=[]
records=list(zip(read('jobs'),read('gain'),read('index'),strict=True))
require(len(records)==4575)
cuts=[Q(i,100) for i in range(21)]+[Q(i,200) for i in range(41,65)]+[Q(12,37)]
for i,(a,b) in enumerate(zip(cuts,cuts[1:])):
    A,B=rr(a),rr(b)
    charges=[R('1e-40'),R('1e-40')]
    income=R(0);used=0
    def add(l,h,omit=False,ir=False):
        for j,s in enumerate((1,-1)):charges[j]+=(h-l)*freq(A,B,l,h,s,omit,ir)
    add(R(0),R(1)/50,ir=True)
    core=list(intervals(i))
    group=[(job.split(),D.split(),record.split()) for job,D,record in records if record.startswith(f'{i} {int(i>=34)} ')]
    for (x,y),(job,D,key) in zip(core,group,strict=True):
        require(list(map(Q,key[2:6]))==[a,b,x,y] and [Q(int(p),int(q)) for p,q in zip(job[:8:2],job[1:8:2])]==[a,b,x,y])
        selected=[r[2:5] for r in ground if r[1]>x/b and (not a or r[0]<=y/a)]
        if not a or y/a>=40:selected.append([Q('4.9907'),Q('5.0512'),Q('.9603')])
        weight=min(z[2] for z in selected)
        require(int(job[8])<=10000*min(z[0] for z in selected) and int(job[9])>=10000*max(z[1] for z in selected))
        require(int(key[6])==int(weight*10**9)-1)
        l,h=rr(x),rr(y)
        X=pi*(4*l/B**2-2*B/(1-B*B).sqrt())
        require(X>36 and max((2*h/((1+amin)*amin)).upper(),(2*B/amin).upper())<3)
        credit=False
        if D[0]!='fail' and float(D[0])>0:
            floor=R(float(D[0]))
            v=floor-2*(floor+2)*(-X).exp()
            require(v>0)
            credit=True;used+=1
            income+=rr(x*(y-x))*v*int(key[6])/10**9
        add(l,h,credit)
    for l,h in itertools.chain(side(R(1)/50,rr(core[0][0]),1.1),side(rr(core[-1][1]),R(30),1.2)):add(l,h)
    g=integer(norm(A)*income);d1,d2=[-integer(-norm(B)*c) for c in charges]
    result=[i,a,b,g,d1,d2,g-d1-d2,used,len(core)]
    results.append(result)
    print(*result,flush=True)
csvrows=[list(map(Q,row)) for row in list(csv.reader(open('data/cover.csv')))[1:]]
for x,y in zip(results,csvrows,strict=True):
    require(x==y,'discrepancy',x,y)
lean=[list(map(int,z.split(','))) for z in re.findall('⟨([^⟩]+)⟩',Path('lean/Rows.lean').read_text())]
require(lean==[[a*7400,b*7400,*r[:3]] for _,a,b,*r in results])
s=Q(1580,6341)
require(cuts[29]<s<cuts[30]<cuts[-1] and 1-s*s==Q(6141,6341)**2)
print('left/right seam differences',s-cuts[29],cuts[30]-s,'overlap',cuts[-1]-s)
print('PASS 45 independent budgets, minimum',min((r[6],r[0]) for r in results))
