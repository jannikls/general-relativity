from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import collections,math,re,sys,json
here=Path(__file__).parent/'data'
spins=['0.90','0.95','0.99']
edges=[4,8,16,32,64,125,200,300,425,575,750,950,1150,1350,1550,1750,*range(2000,12250,250)]
def modes(batch):
    if batch=='adjacent':
        return [(s,l,l-1) for s in spins for l in range(6,11)]
    if batch=='sector':
        return [(s,l,l) for s,b in [('0.90',20),('0.95',20)] for l in range(11,b+1)]
    if batch=='far':
        return [('0.90',l,l) for l in range(21,31)]
    raise ValueError(batch)
def mesh(batch):
    if batch=='adjacent':return edges
    return edges+list(range(12250,30001,250))
def need(ok,msg):
    if not ok: raise ValueError(msg)
def arctan(x):
    v=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(52))
    return v,v+x**105/105
a,b=arctan(Q(1,5)); c,d=arctan(Q(1,239))
pi_lo,pi_hi=16*a-4*d,16*b-4*c

def logsmall(x):
    need(1<=x<=2,'log reduction')
    y=(x-1)/(x+1)
    v=2*sum(y**(2*i+1)/(2*i+1) for i in range(65))
    return v,v+2*y**131/(131*(1-y*y))
@lru_cache(None)
def ends(s,l,m):
    a=Q(s); n=Q(2*l+1,2)
    k=l.bit_length()-1
    x,y=logsmall(n/2**k)
    u,v=logsmall(Q(2))
    t=10**70
    z=math.isqrt(int((1-a*a)*t*t))
    d,e=Q(z,t),Q(z+1,t)
    need(d*d<=1-a*a<e*e,'sqrt')
    h,j=sorted([m*a/(2*(1-d)),m*a/(2*(1-e))])
    b=(40+6*(x+k*u))*d/(4*pi_hi*(1-d))
    B=(40+6*(y+k*v))*e/(4*pi_lo*(1-e))
    return (h-B,j-b),(h+b,j+B)

def interval(rep,p):
    match=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',rep)
    need(match,'decimal syntax')
    a,b,p0=map(int,match.groups())
    need(p0==p and a<=b,'interval')
    return a,b

def chain(cells):
    prev=0
    for lo,hi in sorted(cells):
        need(lo==prev and hi>lo,'overlap or gap')
        prev=hi
    need(prev==1,'absent or incomplete panel')

def witness(text,ends_):
    marks=text.split()
    need(len(marks)==3 and marks[0]=='band','band header')
    for tok,(x,y) in zip(marks[1:],ends_):
        a,b=interval(tok,40)
        need(a<=x*10**40<=y*10**40<=b and b==a+1,'band endpoints')

def coverage(grid,s,l,m):
    (x,y),(u,v)=ends(s,l,m)
    need(y<u and v<Q(grid[-1],1000),'band span')
    for i in range(len(grid)-1):
        a,b=Q(grid[i],1000),Q(grid[i+1],1000)
        need(a<b,'grid')
        if a>v or b<x:continue
        need(a<u and b>y,'clip order')
        yield i

def selected(batch):
    if batch.startswith('l'):
        l=int(batch[1:])
        return [(s,l,m) for s in spins for m in range(-l,l+1,2)],edges
    return modes(batch),mesh(batch)


def records(batch,folder):
    for line in (folder/'bands.jsonl').open():
        exe,job,rows=json.loads(line)
        s,l,m,*_=job.split()
        group=('l'+l if int(l)<=10 and int(l)!=int(m)+1 else 'adjacent') if exe=='band' else exe
        if group==batch:yield job,rows
def add(sums,k,cols):
    if k not in sums:sums[k]=[[0,0] for i in range(5)]
    for acc,(a,b) in zip(sums[k],cols):
        acc[0]+=a;acc[1]+=b

def reduce_batch(batch,stream,total):
    modes_,grid=selected(batch)
    need(grid[0]==4,'IR cutoff')
    cover={(s,l,m,p,j) for s,l,m in modes_ for p in (384,512) for j in range(len(grid)-1)}
    bins=collections.defaultdict(list); sums={}
    for rec in stream:
        job,rows=rec
        label=job.split()
        s=label[0]; l,m,start,count,p=map(int,label[1:])
        need(count>0,'empty job')
        for j in range(start,start+count):
            key=(s,l,m,p,j)
            need(key in cover,'unexpected or duplicate job')
            cover.remove(key)
        witness(rows[0],ends(s,l,m))
        total.update(jobs=1)
        for line in rows[1:]:
            vals=line.split()
            need(len(vals)==15 and vals[:3]==label[:3],'row labels')
            j,index,depth,n,leaves=map(int,vals[3:8])
            need(start<=j<start+count and 0<=depth<=7 and 0<=index<2**depth,'dyadic cell')
            need(20<=n<420 and n%2==0 and leaves>=1,'counts')
            key=(s,l,m,p,j)
            bins[key].append((Q(index,2**depth),Q(index+1,2**depth)))
            cols=[interval(x,23) for x in vals[8:13]]
            for i,(a,b) in enumerate(cols):
                if (i==0 and m) or (i==4 and (l-m)%2):need(a==b==0,'angular zero')
                need(b-a<=10**14//(4*2**depth)+2,'width')
            need(interval(vals[13],30)[0]>0 and interval(vals[14],30)[0]>=0,'gap or error')
            add(sums,key,cols)
            total.update(rows=1,nodes=n,leaves=leaves)
    need(not cover,'missing job')
    bymode={}
    for s,l,m in modes_:
        k=(s,l,m)
        bymode[k]=[[0,0] for i in range(5)]
        for j in coverage(grid,*k):
            pair=[]
            for p in (384,512):
                key=(*k,p,j)
                chain(bins.pop(key,[]))
                pair.append(sums.pop(key))
            cols=[(max(a,c),min(b,d)) for (a,b),(c,d) in zip(*pair)]
            need(all(a<=b for a,b in cols),'384/512 disjoint')
            add(bymode,k,cols)
            total.update(base=1)
    need(not bins and not sums,'out-of-band panels')
    return bymode

def fixed(x):
    return ('-' if x<0 else '')+str(abs(x)//10**23)+'.'+str(abs(x)%10**23).rjust(23,'0')
def table(out,keys):
    lines=['\t'.join([*keys,'degrees','lower','upper'])]
    for k,cols in sorted(out.items()):
        for th,(a,b) in zip([0,30,45,60,90],cols):
            lines.append('\t'.join([*map(str,k),str(th),fixed(a),fixed(b)]))
    return '\n'.join(lines)+'\n'

def collect(batches,folder=here):
    total=collections.Counter()
    allm={}; totals={}; subtotals={}
    for batch in batches:
        bymode=reduce_batch(batch,records(batch,folder),total)
        for k,cols in bymode.items():
            need(k not in allm,'repeated mode')
            allm[k]=cols
            add(totals,(k[0],),cols)
            add(subtotals,(k[0],batch),cols)
    need(total==dict(jobs=9588,base=2455,rows=5960,nodes=499988,leaves=11896),'mesh totals')
    need(len(allm)==180 and sum(all(a==b==0 for a,b in v) for v in allm.values())==47,'empty bands')
    return {'modes.tsv':table(allm,['spin','ell','m']),
            'batches.tsv':table(subtotals,['spin','batch']),
            'totals.tsv':table(totals,['spin'])}


def verify():
    t=collect(['l6','l7','l8','l9','l10','sector','adjacent','far'])
    for k in ('modes.tsv','totals.tsv'):need(t[k]==(here/k).read_text(),k)
    print("PASS 180 signed labels, 2455 clipped cells, both precisions, 900 angle rows")
