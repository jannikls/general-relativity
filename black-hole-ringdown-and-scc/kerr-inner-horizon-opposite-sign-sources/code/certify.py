"""Independent interval reconstruction. No imports from the primary solver."""
from fractions import Fraction as Q
import math,re,sys
from pathlib import Path
from dataclasses import dataclass
def read(n):return Path('logs',n+'.log').read_text()
@dataclass(frozen=True)
class I:
 lo:Q
 hi:Q
 def __post_init__(self):assert self.lo<=self.hi
 def __add__(a,b):return I(a.lo+b.lo,a.hi+b.hi)
 def __sub__(a,b):return I(a.lo-b.hi,a.hi-b.lo)
 def __mul__(a,x):return I(*sorted([a.lo*x,a.hi*x]))
 def meet(a,b):return a.lo<=b.hi and b.lo<=a.hi
 def contains(a,x):return a.lo<=x<=a.hi
 def below(a,x,y):return Q(x)<a.lo and a.hi<Q(y)
 def show(a,n=16):
    t=10**n
    def fmt(x):return ('-' if x<0 else '')+str(abs(x)//t)+'.'+str(abs(x)%t).zfill(n)
    return '['+fmt(a.lo*t//1)+', '+fmt(-(-a.hi*t//1))+']'
def ball(s):
 u,_,v=s.strip(' []\n').partition('+/-')
 c=Q(u.strip() or '0');e=Q(v.strip() or '0')
 return I(c-e,c+e)
def balls(line):return [ball(t) for t in re.findall(r'\[[^]]+\]',line)]
def wide(v):return I(-Q(v),Q(v))
zero=wide(0)
a0=Q('.949211779505')
left,right=Q('.94921177946'),Q('.94921177955')
xa,xb=Q('.9492117795055'),Q('.9492117795065')
offset=lambda a: (a-a0)*10**12
nodes=sorted(q*k for k in (9,27,45,60,72,80,84) for q in (-1,1))
spins=[a0+Q(i,10**12) for i in nodes]
assert left==spins[4] and right==spins[-5] and right-left==Q('9e-11')
def inverse(start,length):
 # Solve for the 14 control values in the child Bernstein basis by exact elimination.
 r=[]
 for i,k in enumerate(nodes):
    t=Q(k-start,length)
    r.append([math.comb(13,j)*t**j*(1-t)**(13-j) for j in range(14)]+[Q(j==i) for j in range(14)])
 for j in range(14):
    u=next(i for i in range(j,14) if r[i][j])
    r[j],r[u]=r[u],r[j]
    r[j]=[v/r[j][j] for v in r[j]]
    for i in range(14):
        if i!=j:r[i]=[v-r[i][j]*b for v,b in zip(r[i],r[j])]
 for i in range(13):
    d=[(b-a)*13*10**12/length for a,b in zip(r[i][14:],r[i+1][14:])]
    assert sum(d)==0 and sum(k*x for k,x in zip(nodes,d))==10**12
    yield d
mat=[r for start in range(-45,45,9) for r in inverse(start,9)]
assert len(mat)==130
# Pairwise Cauchy bound in scaled t, including ds/d(a/M).
R,D=20000,45
pos=nodes[7:]
h=[max(x*x,D*D-x*x) for x in pos]
error=2*10**21*Q(R,R-D)*math.prod(Q(y,R*R-x*x) for x,y in zip(pos,h))
error*=10**12*(Q(1,R-D)+sum(Q(2*D,y) for y in h))
assert error<Q('.00121')
def derivative(label,values,slope):
 inputs=[values[a][0]+wide('1e-14') for a in spins]
 hull=[sum((v*k for k,v in zip(row,inputs)),zero) for row in mat]
 poly=I(min(v.lo for v in hull),max(v.hi for v in hull))
 full=poly+wide(error+Q('1e-6'));raw=full-slope
 print(label,'interpolant',poly.show(9),'optical',full.show(9),'difference',raw.show(9))
 assert full.below('.90','1.30') and raw.below('7.06','7.47')
def tails():
 blocks=read('tails').split('UNIFORM ')[1:]
 assert len(blocks)==2
 ranges={}
 for near,t in zip((True,False),blocks):
    cap=Q('4.59e-14' if near else '2.342e-5')
    total=0;seen=set();modes={}
    for line in t.splitlines()[1:47]:
        l,m,x,y,rest=line.split(' ',4)
        l,m=int(l),int(m)
        assert (l,m) not in seen;seen.add((l,m))
        rest=re.findall(r'\[[^]]+\]|\b0\b',rest);assert len(rest)==2
        total+=sum(ball(p).hi for p in rest)
        if l<24 and Q(x)<Q(y):modes[l,m]=[ball(x),ball(y)]
    assert seen=={(l,m) for l in range(2,25) for m in (-2,2)}
    assert len(modes)==12 and total<cap and balls(t.split('BUDGET ')[1])[2].hi<cap
    assert balls(t.split('SOFT raw density omitted ')[1])[0].hi<Q('2.907e-17')
    ranges[near]=modes
    print('TAIL CAP',near,'printed component upper sum',I(0,total).show(20),'allowed',cap)
 return ranges
def alternate():
 limits=tails()
 table={}
 for key in ('alternate','alt-left','alt-right'):
    data=read(key)
    assert 'prec 320 workers 4' in data
    for seg in data.split('BEGIN ')[1:]:
        a=Q(seg.splitlines()[0])
        assert a not in table
        near=a!=Q('.8')
        assert not near or abs(a-a0)<=Q('1e-10')
        start=limits[near]
        edge={k:v[0] for k,v in start.items()}
        assert list(map(int,re.findall(r'^soft (\d+) ',seg,re.M)))==list(range(2,21))
        ss=balls(seg.split('SHIFT ')[1].splitlines()[0])[0]
        n=int(seg.split('PLAN ')[1].splitlines()[0])
        rows=sorted((int(x.split()[1]),x) for x in seg.splitlines() if x.startswith('P '))
        assert [j for j,x in rows]==list(range(n)) and n==(339 if near else 348)
        total=zero
        for j,line in rows:
            _,_,l,m,method,_=line.split(' ',5);key=(int(l),int(m))
            mid,r,v=balls(line)
            assert int(method) in ((0,1) if int(m)==2 else (2,))
            assert r.lo>0 and (mid-r).meet(edge[key])
            edge[key]=mid+r
            total+=v
        assert all(edge[k].meet(v[1]) for k,v in start.items())
        compact=balls(seg.split('COMPACT ')[1].splitlines()[0])[0]
        assert total.meet(compact)
        out=seg.split('RESULT ')[1].splitlines()[0];assert Q(out.split()[0])==a
        op,raw,ol,oh,rl,rh=balls(out)
        c=I(ol.lo,oh.hi);z=I(rl.lo,rh.hi)
        assert c.meet(op) and z.meet(raw) and (c-ss).meet(z)
        assert c.lo<=compact.hi-Q('4.59e-14' if near else '2.342e-5') and c.hi>=compact.lo+Q('4.59e-14' if near else '2.342e-5')
        assert c.hi-c.lo < (Q('1.01e-13') if near else Q('4.7e-5'))
        print('ALT',out.split()[0],n,'opt',c.show(17),'soft',ss.show(18),'difference',z.show(18))
        table[a]=c,ss,z
 assert set(table)==set(spins+[xa,xb,Q('.8')])
 c,s,z=table[Q('.8')]
 assert c.below('.5114','.5122') and s.below('1.792755578459745','1.792755578459746') and z.below('-1.282','-1.280')
 assert table[left][2].hi<0<table[right][2].lo and table[xa][2].hi<0<table[xb][2].lo
 u=balls(read('softcheck').split(' SLOPE ')[1])
 slope=I(u[-2].lo,u[-1].hi)
 assert slope.below('-6.164','-6.163')
 print('SECANT',((table[right][2]-table[left][2])*Q(1,right-left)).show(9))
 print('P prime remainder',I(0,error).show(14),'slope',slope.show(10))
 derivative('INDEPENDENT',table,slope)
 return table
def verify(alt):
 joined={a:[v] for a,v in alt.items() if a!=Q('.8')}
 for host in ('linux-A','linux-B','darwin'):
    results={256:{},512:{}}
    for prefix in (['fine'] if host=='darwin' else ['fine','nodes-left','nodes-right','ties']):
        data=read(prefix+'-'+host)
        for seg in data.split('BEGIN ')[1:]:
            b,a=seg.splitlines()[0].split();b=int(b);a=Q(a)
            assert a not in results[b]
            s=ball(seg.splitlines()[1][2:])
            plan=ball(seg.split('initial=')[1].splitlines()[0])
            rows=[p for p in seg.splitlines() if p.startswith('CELL ')]
            assert sorted(int(p.split()[1]) for p in rows)==list(range(259))
            total=plan+sum((ball(p.split('value=')[1].split(' rad=')[0]) for p in rows),zero)
            end=seg.split('FINAL ')[1].splitlines()[0]
            arg,opt,raw,p,q=balls(end)
            assert arg.contains(a)
            z=I(p.lo,q.hi)
            assert z.meet(raw) and z.meet(total-s) and (opt-s).meet(z)
            if a in (left,right,xa,xb):
                assert z.hi<0 if a in (left,xa) else z.lo>0
            c=z+s
            joined[a].append((c,s,z))
            results[b][a]=(c,s,z)
    for b,t in results.items():
        assert set(t)==({left,right} if host=='darwin' else set(spins+[xa,xb]))
        if host!='darwin':derivative(host+' '+str(b),t,I(Q('-6.164'),Q('-6.163')))
 for a,items in sorted(joined.items()):
    assert len(items)==(7 if a in (left,right) else 5)
    for x in zip(*items):
        assert max(i.lo for i in x)<=min(i.hi for i in x)
    print('INTERSECTION',offset(a),len(items),'PASS')
 print('PASS 16 near-spin points, 68 package evaluations plus 16 independent evaluations')
if __name__=='__main__':
 alt=alternate()
 if '--alternate-only' not in sys.argv:verify(alt)
