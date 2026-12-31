from provenance import historical
"""Finite enclosures, matched evidence, real Hermite remainder, outward decimal decisions."""
import sys, re
from fractions import Fraction as Q
from math import prod, ceil, floor
from pathlib import Path
import panels,flanks
import omissions
from omissions import Interval as I
sys.path.insert(0,str(Path(__file__).parent/'inputs'))
import tails, calibration
if not __debug__:
    raise RuntimeError('Assertions required')
C=Q(panels.CENTER)
NODES=[Q(x) for x in ('0.86196985951','0.8619698595246',panels.CENTER,'0.86196985952495','0.86196985954')]
def decimals(x,n=20):
    def fmt(a):
        s=str(abs(a)).zfill(n+1)
        return ('-' if a<0 else '')+s[:-n]+'.'+s[-n:]
    return '['+fmt(floor(x.lo*10**n))+','+fmt(ceil(x.hi*10**n))+']'

def parse_ball(x,p):
    m=re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-'+str(p),x)
    assert m,x
    return I(*[Q(int(v),10**p) for v in m.groups()])

def parse(lines,spins,keys):
    data={}
    for line in lines:
        a,l,j,n,leaves,*values=line.split()
        assert a in spins and len(values)==5
        a,l,j,n,leaves=Q(a),int(l),int(j),int(n),int(leaves)
        k=(a,l,j)
        assert k not in data and 20<=n<300 and n%2==0 and 1<=leaves<=2**14
        balls=[parse_ball(x,p) for x,p in zip(values,[32,36,28,28,28])]
        assert all(b.lo>=0 for b in balls[1:])
        assert j<64 or balls[1].lo==balls[1].hi==1
        data[k]=(n,leaves,*balls)
    assert data.keys()=={(Q(a),l,j) for a in spins for l,j in keys},'mesh mismatch'
    return data

def mesh(first,stop):
    return [(l,j) for l,i in enumerate(first) for j in range(i,stop)]

def reduce(data,a,err):
    return sum((v[2] for k,v in data.items() if k[0]==a),I(-err,err))

def audit(path,host,src,threads=None):
    lines=Path(path).read_text().splitlines()
    arch='arm64' if host=='arm' else 'x86_64'
    assert lines[0]==f'HOST {host} {arch} {threads or panels.LIMIT[host]}'
    for i,f in enumerate((src+'.cpp','build.sh','env.sh','include/grproof/arb_core.hpp',
                          'include/grproof/v5/validated_kernel.hpp'),1):
        assert lines[i]==f'SHA {f} {historical(panels.digest(f))}'
    for j,key in enumerate(['sample-release','sample-checked'],6):
        assert re.fullmatch('SHA '+key+' [a-f0-9]{64}',lines[j])
    assert lines[6][-64:]!=lines[7][-64:]
    assert 'clang version' in lines[8] and lines[9]=='PAIRED'
    return lines[10:]

def center(err):
    hosts={}
    for host in panels.LIMIT:
        start=audit('evidence/start/'+host+'.log',host,'inputs/reference')
        end=audit('evidence/'+host+'.log',host,'sample')
        assert end[-1]=='PASS '+str(len(end)-1)
        assert all(s.startswith('tar: Ignoring unknown extended header') for s in
                   Path('evidence/'+host+'.stderr').read_text().splitlines())
        hosts[host]=parse(start+end[:-1],[panels.CENTER],panels.keys(host))
        print(host, len(start),'+',len(end)-1,'paired',decimals(reduce(hosts[host],C,0),24))
    assert not (hosts['x86a'].keys() & hosts['x86b'].keys())
    x86={**hosts['x86a'],**hosts['x86b']}
    arm=hosts['arm']
    assert x86.keys()==arm.keys()
    exact=0
    for k,v in x86.items():
        w=arm[k]
        assert v[:2]==w[:2]
        x,y=v[2],w[2]
        assert x.lo<=y.hi and y.lo<=x.hi
        exact+=int(x.lo==y.lo and x.hi==y.hi)
    x,y=reduce(x86,C,0),reduce(arm,C,0)
    print('x86 and ARM panel overlaps',len(arm),'identical intervals',exact)
    print('x86',decimals(x,25),'ARM',decimals(y,25))
    return I(min(x.lo,y.lo)-err,max(x.hi,y.hi)+err)

def input_rows(name,spins,first,stop=91):
    return parse(Path('inputs/'+name+'.tsv').read_text().splitlines(),spins,mesh(first,stop))

def ref():
    data=input_rows('reference',['0.90'],panels.START[:15])
    f=reduce(data,Q('.9'),calibration.verify())
    print('F(.9)',decimals(f,22))
    assert Q('-.000195634794739129')<f.lo<f.hi<Q('-.000195634794739046')
    return -f/10**76

def extension():
    hosts={}
    for host in panels.LIMIT:
        path='evidence/flanks/'+host
        rows=audit(path+'.log',host,'sample')
        assert rows[-1]=='PASS '+str(len(rows)-1)
        assert all(s.startswith('tar: Ignoring unknown extended header') for s in
                   Path(path+'.stderr').read_text().splitlines())
        hosts[host]=parse(rows[:-1],flanks.SIDES,[(l,j) for l,j in panels.keys(host) if l>=15 or j>=91])
    assert not (hosts['x86a'].keys() & hosts['x86b'].keys())
    x86={**hosts['x86a'],**hosts['x86b']}
    arm=hosts['arm']
    assert x86.keys()==arm.keys()
    exact=0
    for k,v in x86.items():
        w=arm[k]
        assert v[:2]==w[:2]
        x,y=v[2],w[2]
        assert x.lo<=y.hi and y.lo<=x.hi
        exact+=int(x.lo==y.lo and x.hi==y.hi)
    print('Flanks x86 and ARM overlaps',len(arm),'identical intervals',exact)
    res={}
    for a in map(Q,flanks.SIDES):
        x,y=reduce(x86,a,0),reduce(arm,a,0)
        res[a]=I(min(x.lo,y.lo),max(x.hi,y.hi))
    return res

def samples():
    cap=omissions.verify()
    data=input_rows('spin',tails.BRACKET,tails.FIRST)
    data.update(input_rows('refine',['0.8619698595246','0.86196985952495'],panels.START[:15]))
    extra=extension()
    values=[]
    for a,name in zip(NODES,['wide','refine','center','refine','wide']):
        f=center(cap[name]) if a==C else reduce(data,a,cap[name])
        if name=='refine':
            assert f.lo*f.hi>0
            f=reduce(data,a,cap['center'])+extra[a]
        print('full F',a,decimals(f,23))
        values.append(f)
    return values

def slope(x,values,D5):
    # Interpolate after removal of a fixed line to reduce dependency.
    linear=Q('-.00734')
    b=I(linear)
    R=Q(0)
    for i,a in enumerate(NODES):
        others=NODES[:i]+NODES[i+1:]
        num=sum(prod(x-t for t in others if t!=s) for s in others)
        den=prod(a-t for t in others)
        b=b+(values[i]-(a-C)*linear)*num*Q(1,den)
        R+=prod(max(abs(x.lo-t),abs(x.hi-t)) for t in others)
    return b+I(-R*D5,R*D5)

def prove(values,D5,left=NODES[1],right=NODES[3]):
    n=64
    parts=[slope(I(left+(right-left)*i/n,left+(right-left)*(i+1)/n),values,D5) for i in range(n)]
    deriv=I(min(p.lo for p in parts),max(p.hi for p in parts))
    x=I(left,right)
    d=I('.5069595262','.5069595263')
    assert d.lo**2 < 1-x.hi**2 < 1-x.lo**2 < d.hi**2
    pi=I('3.1415926','3.1415927')
    # T = g F, g'/g=-2a/(d²(1-d))
    g=d**2/(16*pi*(1-d)**2)
    f=values[2]+(x-C)*deriv
    dt=g*(deriv-2*x*f/(d**2*(1-d)))
    print('F derivative',decimals(deriv,10),'T derivative',decimals(dt,12))
    assert deriv.hi<0 and dt.hi<0
    zero=C+values[2]/(-deriv)
    assert left<zero.lo<zero.hi<right
    print('zero',decimals(zero,19))
    return zero,dt

D5=21*10**38
def outside(x,values):
    b=(C-x)*Q('.00734')
    for i,t in enumerate(NODES):
        num=prod(x-m for m in NODES if m!=t)
        den=prod(t-m for m in NODES if m!=t)
        b=b+(values[i]-(C-t)*Q('.00734'))*num*Q(1,den)
    e=D5*prod(max(abs(x.lo-m),abs(x.hi-m)) for m in NODES)
    return b+I(-e,e)

def verify(s):
    left,right=Q('.861969859496'),Q('.861969859554')
    assert Q('.86196')<=left<NODES[0]<NODES[4]<right<=Q('.86198')
    assert s[0].lo>0 and s[1].lo>0 and s[3].hi<0 and s[4].hi<0
    z,d=prove(s,D5,NODES[0],NODES[4])
    assert Q('-.00020366')<d.lo<d.hi<Q('-.00010527')
    z,d=prove(s,D5)
    assert Q('-.00015485')<d.lo<d.hi<Q('-.00015409')
    assert Q('0.861969859524786588')<z.lo<z.hi<Q('0.861969859524786802')
    for digits,want in [(12,861969859525),(14,86196985952479),(15,861969859524787)]:
        assert want-Q(1,2)<z.lo*10**digits<z.hi*10**digits<want+Q(1,2)
    for a,b,sgn in [(left,NODES[0],1),(NODES[4],right,-1)]:
        n=64
        vals=[sgn*outside(I(a+(b-a)*i/n,a+(b-a)*(i+1)/n),s) for i in range(n)]
        margin=min(v.lo for v in vals)
        print('additional flank',a,b,sgn,'margin',floor(margin*10**18),'x 1e-18')
        assert margin>0
    return z

if __name__=='__main__':
    import derivative
    derivative.verify()
    ref()
    verify(samples())
