"""Reconstruct every assigned mode and numerical budget from the worker transcripts."""
from pathlib import Path
import re, json, hashlib, math, sys
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb as B,ctx
import axis,deck,outer,peaks,refine,split
if not __debug__:raise RuntimeError('Assertions required')
jobs={'axis':('linux-b','axis',4,[256,512]),
'peaks':('darwin','peaks',4,[256,512]),'summit':('darwin','summit',4,[256,512]),
'field':('linux-a','field',15,[256]),'west':('darwin','field',4,[512]),
'east':('darwin','field',4,[512]),'north':('linux-a','field',13,[512]),
'south':('linux-a','field',13,[512]),
'low':('linux-b','pocket',4,[256,512]),'rest':('linux-b','rest',4,[256,512]),
'wings':('linux-b','wings',1,[256,512]),'fine':('linux-b','fine',16,[256]),'fine512':('linux-a','fine',9,[512])}
logname={}
servers={'darwin':'darwin','linux-a':'linux-a','linux-b':'linux-b'}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(job,suffix='txt'):
    return [tuple(map(int,l.split())) for l in Path('data',job+'.'+suffix).read_text().splitlines()]
def parse(job,prec,first=False):
    host,prog,threads,ps=jobs[job]
    assert prec in ps
    log=logname.get(job,job)
    if job=='fine512':job='fine'
    key=table(job)
    assert len(key)==len(set(key))
    s=Path(f'logs/{log}.log').read_text()
    assert servers[host] in s.splitlines() and f'threads {threads}' in s.splitlines()
    assert 'terminated by signal' not in s
    if host=='darwin':assert threads<=4
    hashes={p:h for h,p in re.findall(r'^([0-9a-f]{64})  ((?:src|data)/\S+)$',s,re.M)}
    driver='slim' if job in ('north','south') else 'high' if job in ('peaks','axis') else 'go'
    if log=='fine512':driver='second'
    required={f'src/{prog}.cpp',f'src/{driver}.sh',f'data/{job}.txt'}
    if job=='wings':required.add('data/wings.inc')
    assert required<=hashes.keys(),(job,required-set(hashes))
    for f,h in hashes.items():
        authorized={p:(a,b) for a,b,p in (line.split() for line in Path('records/source-map.txt').read_text().splitlines())}
        assert sha(f)==h or authorized.get(f)==(h,sha(f)),(f,job,h,sha(f))
        if f.endswith(('.hpp','.cpp','.h','.inc')):
            for x in re.findall(r'#include "([^"]+)"',Path(f).read_text()):assert 'src/'+x in hashes
    assert s.count(f'BEGIN {job} {prec} {len(key)} FLINT ')==1
    if not first:
        assert s.count('\nROW ')==len(ps)*len(key)
        for bits in ps:assert s.count(f'PASS {job} {bits}\n')==1
        counts=[sum('ERROR' in l for l in s.splitlines() if l.startswith(f'ROW {p} ')) for p in ps]
        assert list(map(int,re.findall(r'FAILED_ROWS (\d+)',s)))==counts
        if host=='linux-a':
            rss=list(map(int,re.findall(r'Maximum resident set size \(kbytes\): (\d+)',s)))
            assert len(rss)==len(ps) and max(rss)<(980000 if driver=='slim' else 1150000 if driver=='second' else 1600000)
    d={}
    for l in s.splitlines():
        if not l.startswith(f'ROW {prec} '):continue
        info,values=l.split(' : ')
        i=int(info.split()[2]);r=tuple(map(int,info.split()[3:]))
        assert 0<=i<len(key) and r==key[i] and r not in d
        d[r]=None if 'ERROR' in values else re.findall(r'\[[^\]]+\]|\S+',values)
    assert len(d)==len(key),(job,len(d),len(key))
    print(job,prec,len(d),'rejected in transcript',sum(v is None for v in d.values()))
    return d
def floor(x):return int((x*10**6).lower().floor().unique_fmpz())
def ceil(x):return -floor(-x)
def spin(n):return Q(4000000*n,4000000000000+n*n)
def geo(t,r):
    assert 0<r<1
    return t/(1-r)
def tails(bands,lo,hi):
    z=B(hi)/10**6;Z=B(lo)/10**6
    pi=B.pi();J=(1+z*z)/(16*pi*pi);u=z/2
    h=(z*z-1)/4;hl=(Z*Z-1)/4;d=1-2/(1+z*z)
    f=J/(hl*hl);L=840;M=3401
    assert u<B("3.01") and h<9 and hl>3
    A=B('0.32');beta=B('0.4')
    assert 1-8/B(L)**2-4*A/L-8*A**2>beta**2 and beta*L>5
    base=(d*A/2).exp()*(B(1).exp()*d*A/(4*beta))**beta
    a=geo(3*L*f*200*((1+A)*L)**4*A*L*2*h/pi*(1+8*pi*L/hl)*B(10).sqrt()*base**L,base*(1+1/B(L))**7)
    b0=(A-u/14)/h
    assert b0*L>1
    b=geo(3*L*f*400*((4+A)*L)**5*(-2*pi*b0*L).exp()/(2*pi/h-5/L),(-2*pi*b0).exp()*(1+1/B(L))**6)
    c=2*L**2*J*400*(5*L+126)**4*14*(-28*pi).exp()/5
    D=B(0)
    for m,l in sorted(bands):
        T=B(275 if m>=165 and m==l else 290)/100
        n=2*l+1;w=m+u*T;v=w*w+4*w
        G=2*(n*n+v*v)*(pi/(2*n)+((l*(l+1)+4*w+n+B(1)/4).sqrt()+B(1)/2)/(n*n))
        if m>2:G=G.min((l*(l+1)+v)/(m-2))
        r=(v+4)/2
        p=r.max(B(n)/2)
        G=G.min((p*p+r*r)*(pi/(2*p)+(l*(l+1)+r+p+B(1)/4).sqrt()/(p*p)))
        D+=(1 if m<=9 else 2)*J*G*2*T*(-2*pi*T).exp()/(2*pi-6/T)
    def ext(T):return 13*300*J*4*T*(-2*pi*T).exp()/(2*pi-3/T)
    e=sum(ext(B(t)/100)*sum(m*m for m in range(left,right)) for left,right,t in
          [(8,9,255),(9,11,290),(11,13,350),(13,16,420),(16,38,480),(38,1170,530),(1170,M,620)])
    g=geo(ext(B('6.2'))*M*M,(-B('12.4')*pi/M).exp()*(1+1/B(M))**5)
    return [a,b,c,D,e,g]
@lru_cache(maxsize=300000)
def endpoint(s,sgn):
    if s.startswith('['):
        a,b=s[1:-1].split('+/-')
        assert Q(b)>=0
        return Q(a.strip() or '0')+sgn*Q(b)
    return Q(s)
def assignments():
    assert deck.spans()==[(i,i+60000) for i in range(5400000,6000000,60000)]
    assert spin(10800000)==Q(135,377) and spin(12000000)==Q(12,37)<Q(1,3)
    assert deck.last==[14,18,22,25,28,31,34,37]
    assert table('field')==deck.field()==sum([table(j)for j,_,_ in split.chunks],[])
    assert table('axis')==list(axis.split_axis())
    assert table('peaks')==[peaks.peak(i) for i in range(165,721)]
    assert table('summit')==[peaks.peak(i) for i in range(558,721)]
    assert table('wings','inc')==list(deck.pairs()) and table('wings')==deck.spans()
    assert table('low')==list(outer.low()) and table('fine')==list(refine.fine())
    ed=outer.ed
    assert ed[0]==2 and ed[-1]==840 and 92 in ed and sorted(set(ed))==ed
    assert table('rest')==[(a,b,l,h)for a,b in reversed(deck.spans())for l,h in zip(ed,ed[1:])]
    origin={p:h for h,p in (s.split() for s in Path('data/inputs.sha256').read_text().splitlines())}
    for path,digest in origin.items():
        assert sha(path)==digest,path
    assert len(origin)==20
def groups(d,span):
    a,b=span
    actual=[(r[2:],v) for r,v in d['fine'].items() if r[0]<=a and r[1]>=b]
    assert len(dict(actual))==len(actual)==151
    return dict(actual)
def partition(modes,g):
    sections={i:[] for i in range(3401)}
    for m,l in modes:sections[m].append((l,l))
    inf=[]
    for (m,e,k,K,n,N,T,F,h),v in g.items():
        assert m>=8 and n>=1 and N%2==0 and 80<=N<=6144 and k>=0
        assert len(v)==(12 if m>=150 and K>=0 else 6) and B(v[0])>=0 and int(v[2])>=2*n and int(v[2])>=int(v[3])>=int(v[4])>=0
        if not e:
            inf.append((m,k,K,T))
            assert (1+B(1)/m)**4*B(v[1]).exp()<B('.999')
            continue
        assert m<=e<=3400 and (K>=k or K==-1 and k>=1)
        for i in range(m,e+1):
            sections[i].append((i+k,14*i-1 if K<0 else i+K))
            assert T*i>=m*(255 if i==8 else 290 if i<=10 else 350 if i<=12 else 420 if i<16 else 480 if i<38 else 530 if i<1170 else 620)
    assert inf==[(3401,0,-1,620)]
    for m,iv in sections.items():
        p=max(m,2)
        for a,b in sorted(iv):
            assert p==a<=b,(m,p,a,b)
            p=b+1
        assert p==(deck.last[m]+1 if m<8 else 14*m),(m,p)
def num(m,l):
    use=m==l and m<=100 or 2<=m<=18 and l==m+1
    return 256-(0 if m<=28 else 145 if m<=56 else 190) if use else 0
def check_direct(D):
    modes={}
    for r,v in D.items():
        m,l,x,y,n,N,s,p,a,b,h=r
        assert (a,b)==(5400000,6000000) and 10*(a+b)>(h+10)*(b-a) and h>10
        assert x<y and N%2==0 and n>1 and s>10 and p>=96
        assert v and len(v)==5+10*(1+num(m,l)),(r,v and len(v))
        peak=m==l and m>=165
        assert 0<=B(v[0])<B('0.5') and 0<=B(v[1])<B('1e-5' if peak else '2e-4')
        assert 1<=int(v[2])<600 and 2<=int(v[3])<1000 and int(v[3])%2==0
        assert B('7.9e-8' if peak else '2.9e-7')<B(v[4])<B('.001')
        modes.setdefault((m,l),[]).append((x,y))
    assert len(D)==2098 and len(modes)==1955 and sorted(modes)==table('wings','inc')
    for (m,l),iv in modes.items():
        stop=275 if m==l and m>=165 else 290
        t=-32*m if m<=9 else -stop
        if 1<=m<=9:assert 38*a>=200_000_000 and 32*b<200_000_000
        for x,y in sorted(iv):
            assert t==x<y
            t=y
        assert t==stop
    return modes
def zone(j):
    return sum(j<b for b in (236,226,216,206,195,185))
def load(p,first=False):
    ctx.prec=p
    d={j:parse(j,p,first)for j in jobs if p in jobs[j][3]}
    if p==512:d['fine']=d.pop('fine512')
    D=d['field'] if p==256 else d['west']|d['east']|d['north']|d['south']
    skip={(0,4),(0,5)}
    assert all(v is not None or r[:2] in skip for r,v in D.items())
    D={r:v for r,v in D.items() if r[:2] not in skip}|d['axis']
    assert all(v is not None or r[0]>=558 for r,v in d['peaks'].items())
    D=D|{r:v for r,v in d['peaks'].items() if r[0]<558}|d['summit']
    modes=check_direct(D)
    for job,n in [('low',2),('rest',3),('wings',7)]:
        assert all(v and len(v)==n and all(B(s)>=0 for s in v)for v in d[job].values())
    for r,v in d['fine'].items():
        assert v and all(B(s)>=0 for s in v[:1]+v[6:]),(r,v)
    for j in range(256):
        x=(B.pi()*(j+1)/512).cos()
        assert sum(x>B(t)/100 for t in range(12,43,6))==zone(j)
    for span in deck.spans():
        g=groups(d,span)
        partition(modes,g)
        for m in range(1,8):
            part=[l for (x,y,k,f,t) in d['low'] if x<=span[0] and span[1]<=y and k==m for l in range(f,t+1)]
            assert sorted(part)==list(range(deck.last[m]+1,92))
        tv=list(map(B,d['wings'][span]))
        aux=tails(modes,*span)
        assert all(x.overlaps(y) for x,y in zip(tv,[sum(aux),*aux])),(span,tv,aux)
        assert ceil(tv[0])==ceil(sum(aux))
    return D,d
def ledger(D,d,p,exact):
    ctx.prec=p
    low=(lambda s:endpoint(s,-1)) if exact else (lambda s:B(s).lower())
    up=(lambda s:endpoint(s,1)) if exact else (lambda s:B(s).upper())
    zero=Q(0) if exact else B(0)
    down=(lambda t:math.floor(t*10**6)) if exact else floor
    upward=(lambda t:math.ceil(t*10**6)) if exact else ceil
    out=[]
    for i,span in enumerate(deck.spans()):
        node=[zero]*256
        direct=zero
        for r,v in D.items():
            n=num(*r[:2])
            k=5+i*(1+n)
            assert B(v[k])>=0
            direct+=up(v[k])
            for j in range(n):
                node[256-n+j]+=max(zero,low(v[k+j+1]))
        blocks=groups(d,span)
        high=[sum(up(v[5+j if j and len(v)>6 else 0]) for v in blocks.values())for j in range(7)]
        other=sum(up(s)for r,v in d['rest'].items() if r[:2]==span for s in v[:3 if r[2]>=92 else 2])
        small=sum(up(s)for r,v in d['low'].items() if r[0]<=span[0] and r[1]>=span[1] for s in v)
        exterior=up(d['wings'][span][0])
        F=list(map(down,node));H=list(map(upward,high))
        costs=list(map(upward,[direct,other+small,exterior]))
        out.append((F,H,costs))
        print('exact' if exact else 'Arb',p,span,'gmin',min(F),'group',*H,'direct/rest/ext',*costs,flush=True)
        if exact:
            for k in (0,1,2):
                print('  offset',k,'uniform cost micro (infinite group separate)',upward(sum(up(v[0])for r,v in blocks.items()if r[1] and r[2]==k)))
            print('  infinite central',upward(sum(up(v[0])for r,v in blocks.items()if not r[1])))
    return out
def combine(two):
    rows=[];prof=['chart_left,latitude_index,zone,retained_gain_micro,group_upper_micro,net_micro']
    for i,(l,r) in enumerate(deck.spans()):
        F=[min(v)for v in zip(*(q[i][0]for q in two))]
        H=[max(v)for v in zip(*(q[i][1]for q in two))]
        D,R,T=[max(v)for v in zip(*(q[i][2]for q in two))]
        assert min([*F,*H,D,R,T])>=0
        zones=[[min(F[j]for j in range(256)if zone(j)==z),H[z]]for z in range(7)]
        net=[f-H[zone(j)]-D-R-T for j,f in enumerate(F)]
        # Use the binding pair, preserving the actual zone values in the row.
        f,h=min(zones,key=lambda w:w[0]-w[1])
        assert f-h-D-R-T==min(net)
        print(l,'pole/equator',F[0],F[-1],'unpaired',min(F)-H[0]-D-R-T,'paired',min(net),'panel',net.index(min(net)))
        rows.append([[2*l,2*r,f,D,h,R,T,min(net)],zones])
        for j in range(256):prof.append(f'{l},{j},{zone(j)},{F[j]},{H[zone(j)]},{net[j]}')
    assert all(r[-1]>=13296 for r,z in rows),[r[-1] for r,z in rows]
    return rows[::-1],'\n'.join(prof)+'\n'
def main():
    assignments();two=[]
    first='--first' in sys.argv
    for p in ([256] if first else [256,512]):
        D,d=load(p,first)
        a=ledger(D,d,p,False)
        b=ledger(D,d,p,True)
        assert a==b
        two.append(a)
    rows,prof=combine(two)
    if first:return
    for name,val in [('ledger.json',json.dumps(rows,indent=2)+'\n'),('latitude.csv',prof)]:
        path=Path('data',name)
        if '--emit' in sys.argv:path.write_text(val)
        else:assert path.read_text()==val
    print('PASS two precisions, exact rational reconstruction, continuous tiling, budgets')
if __name__=='__main__':main()
