from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from hashlib import sha256
from functools import lru_cache
import re,json
def need(test,msg):
    if not test:raise ValueError(msg)
def sha(data):return sha256(data).hexdigest()
def parse(s,p):
    match=re.fullmatch(r'\[(\d+),(\d+)\]e-(\d+)',s)
    need(match,'nonnegative endpoint pair')
    a,b,k=map(int,match.groups())
    need(k==p and a<=b<=a+1 and b>0,'decimal bounds')
    return Q(b,10**p)
def below(w):
    # All comparisons are far from ties. Recount independently with 65-digit Decimal.
    need(abs(w-D('.18'))>D('1e-40'),'uncertain cell comparison')
    return w<D('.18')
@lru_cache(None)
def mesh(spin):
    with localcontext() as ctx:
        ctx.prec=65
        pi=D('3.1415926535897932384626433832795028841971693993751058209749445923')
        a=D(spin)/100; d=(1-a*a).sqrt(); O=(1+d)/(2*a); B=2*pi*(1-d)/d
        tail=sum(not below(O*i/100+j/(40*B)) for i in range(1,101) for j in range(-9,11))
        degrees={}
        for l in range(6,88):
            n=D(l)+D('.5'); y=12+3*(n/D('6.5')).ln();count=0
            active=[]
            for m in range(-l,l+1):
                j=l-m
                if l<=10 and (j%2==0 or j==1):continue
                if below((O*m+y/B)/n):continue
                active.append(m)
                step=D('.25') if l<42 and j<=3 else D(1) if l<42 else D(2)
                z=0
                while z<=y:  # Ell 6 includes an extra zero-width endpoint.
                    w=min(y,z+step)
                    count+=sum(not below((O*m+b/B)/n) for b in (-z,w))
                    z+=step
            degrees[l]=(active,count)
    return tail,degrees
def charge(line,l,m):
    f=line.split()
    need(len(f)==5 and f[:3]==['mode',str(l),str(m)],'lost mode')
    v,d=parse(f[3],32),parse(f[4],15)
    need(0<d<2*l and v<Q('1e-3'),'magnitude')
    return v,d
def decode(job,rows):
    s,b,lo,hi=map(int,job.split())
    need((lo,hi)==(6,88) and rows[0]==f'trace {s} {b} 6 88 256','trace label')
    it=iter(rows[1:]);tail,degrees=mesh(s)
    f=next(it).split()
    need(len(f)==4 and f[:2]==['tail',str(tail)] and parse(f[2],12)>Q('1e-4'),'infinite gap')
    cost=parse(f[3],30)
    total=tail
    modes={}
    for l,(active,count) in degrees.items():
        for m in active:
            modes[l,m]=charge(next(it),l,m)
        need(next(it)==f'degree {l} {count}','degree coverage')
        total+=count
    need(list(it)==[f'complete {total}'],'rectangle count')
    return cost,modes,total
def rejected(fn,*args):
    try:fn(*args)
    except (ValueError, StopIteration):return
    raise ValueError('false record accepted')
def losses(archive):
    # Rational upper coefficients for (3), in ascending angle order.
    coeff=[(Q('3.733'),Q(2)),(Q('1.708'),Q('1.415')),(Q(1),Q('1.155')),(Q('0.5'),Q(1))]
    need(Q('1.733')**2>3 and Q('1.415')**2>2 and Q('1.155')**2*3>4,'angular bounds')
    charges={}
    for spin,last in [(90,30),(95,20),(99,10)]:
        a,x,k=archive[spin,384];b,y,h=archive[spin,512]
        need(k==h and x.keys()==y.keys(),'precision coverage')
        # Upper majorants depend on enclosure inflation. Use the larger charge.
        tail=max(a,b)
        total=[tail]*4;above=tail
        for (l,m),(f,d) in x.items():
            f2,d2=y[l,m]
            need(d==d2 and max(f,f2)<=2*min(f,f2),'precision comparison')
            f=max(f,f2)
            if 11<=l<=last and m==l:continue
            for i,(p,q) in enumerate(coeff):
                if i==3 and (l-m)%2:continue
                total[i]+=f*(p+q*d)
                if i==3 and l>=40:above+=f*(p+q*d)
        charges[spin]=total,above
        print(spin,k,'rectangles per run. Trace loss bounds at 30,45,60,90 and eq from 40',
              *[f'{float(v):.9g}' for v in total+[above]])
    return charges
def pair(word, k):
    m = re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-'+str(k),word)
    need(m and int(m[1])<=int(m[2]), 'invalid interval')
    return int(m[1]), int(m[2])

def upper(word,k):
    lo,hi = pair(word,k)
    need(0<=lo<=hi<=lo+1 and hi>0, 'majorant endpoints')
    return Q(hi,10**k)

def chain(cells):
    last = 0
    for a,b in sorted(cells):
        need(last==a<b, 'dyadic gap or overlap')
        last = b
    need(last==1, 'short panel')

def decode_gain(job,lines):
    s,b,lo,hi = map(int,job.split())
    need((lo,hi)==(6,40) and lines[0]==f'gain {s} {b} 6 40 508','gain header')
    it = iter(lines[1:])
    boxes, modes, counts = 0, {}, []
    for l in range(6,41):
        for m in (range(-50,50) if l==40 else range(-l,l+1)):
            w = next(it).split()
            need(len(w)==5 and w[:3]==['mode',str(l),str(m)], 'gain mode')
            modes[l,m] = upper(w[3],30),upper(w[4],30)
        w = next(it).split()
        need(len(w)==3 and w[:2]==['degree',str(l)] and int(w[2])>0, 'degree')
        counts.append(int(w[2]))
        boxes += counts[-1]
    need(list(it)==['complete '+str(boxes)] and boxes=={90:85655,95:81428}[s], 'gain count')
    return counts,modes

def mesh99():
    # Independent recount, including the zero-width last cell at l=6.
    with localcontext() as ctx:
        ctx.prec = 65
        pi = D('3.1415926535897932384626433832795028841971693993751058209749445923')
        a = D('.99')
        d = (1-a*a).sqrt()
        O,B = (1+d)/(2*a), 2*pi*(1-d)/d
        def keep(x):
            need(abs(x-D('.18'))>D('1e-40'),'near mesh tie')
            return x>D('.18')
        tail = sum(keep(O*i/100+j/(40*B)) for i in range(1,101) for j in range(-9,11))
        degrees = {}
        for l in range(6,88):
            n = D(l)+D('.5')
            y = 12+3*(n/D('6.5')).ln()
            active, count = [], 0
            for m in range(-l,l+1):
                if not keep((O*m+y/B)/n):
                    continue
                active.append(m)
                step = D('.25') if l<42 and l-m<=3 else D(1) if l<42 else D(2)
                z = 0
                while z<=y:
                    count += sum(keep((O*m+v/B)/n) for v in (-z,min(y,z+step)))
                    z += step
            degrees[l] = active,count
    return tail,degrees

def decode_loss(job,lines,mesh):
    n,degrees = mesh
    need(lines[0]=='trace '+job+' 256', 'loss header')
    it = iter(lines[1:])
    w = next(it).split()
    need(len(w)==4 and w[:2]==['tail',str(n)] and pair(w[2],12)[0]>0, 'strip margin')
    tail = upper(w[3],30)
    modes = {}
    for l,(active,count) in degrees.items():
        for m in active:
            w = next(it).split()
            need(len(w)==5 and w[:3]==['mode',str(l),str(m)], 'loss mode')
            modes[l,m] = upper(w[3],32),upper(w[4],15)
        need(next(it)==f'degree {l} {count}', 'loss mesh')
        n += count
    need(n==75532 and list(it)==[f'complete {n}'], 'loss count')
    return tail,modes

def high(s):
    row, = [v for v in ROWS if Q(v[0])==Q(s,100)]
    bound(row,check_constants())
    _,eta,K,N,_ = map(Q,row)
    r = Q('.60')
    W = Q(13)
    need(eta*(1-r)>=Q('.5') and K*r*W>=9, 't>=2 coverage')
    value = 11*N*N*r**-4*W**3/((K*r-3/W)*exp_lo(K*r*W))
    need(value<Q('1e-16'),'high end')
    return value

def bigger(a,b):
    need(max(a,b)<=2*min(a,b),'precision discrepancy')
    return max(a,b)


from tails import exp_lo
from uv.check import ROWS,check_constants,bound
from collections import defaultdict
BITS=(384,512)
def verify(folder):
    def get(name):
        out={}
        for rec in (folder/(name+'.jsonl')).read_text().splitlines():
            prog,job,rows=json.loads(rec)
            key=tuple(map(int,job.split()[:2]))
            need(name==prog and key not in out,'paired job')
            out[key]=(job,rows)
        expect={(s,b) for s in {'trace':[90,95,99],'gain':[90,95],'loss':[99]}[name] for b in BITS}
        need(set(out)==expect,'cost coverage')
        return out
    tr={}
    for key,(j,v) in get('trace').items():
        tr[key]=decode(j,v)
        rejected(decode,j,v[:2]+v[3:])
    neg=losses(tr)
    gain=get('gain')
    loss=get('loss')
    parts={}
    for s in (90,95):
        (counts,a),(other,b) = [decode_gain(*gain[s,p]) for p in BITS]
        need(counts==other and a.keys()==b.keys(),'paired gain mesh')
        costs = {k:sum(bigger(x,y) for x,y in zip(a[k],b[k])) for k in a}
        parts[s] = [sum(v for (l,m),v in costs.items() if l<40),
                    sum(v for (l,m),v in costs.items() if l==40), Q('1e-16')]
        high(s)
    mesh = mesh99()
    (t,a),(u,b) = [decode_loss(*loss[99,p],mesh) for p in BITS]
    need(a.keys()==b.keys(),'paired loss mesh')
    parts[99] = [sum(bigger(a[k][0],b[k][0])*bigger(a[k][1],b[k][1]) for k in a),
                 bigger(t,u),Q('4.3e-11')]
    for s,values in parts.items():
        print('PASS',s,'finite, infinite, other',*[f'{float(v):.12g}' for v in values])
    return neg,parts

