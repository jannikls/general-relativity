if not __debug__: raise SystemExit("Refusing optimized Python (-O or -OO). Assertions are required.")
"""Audit upstream geometry and invert the *actual* Kerr-Newman transport. Use an unrelated charge equation."""
if not __debug__: raise RuntimeError("Run with Python assertions enabled")
import sys,os,gzip,csv,hashlib
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from itertools import product
P=Path(__file__).resolve().parent
B,C,D,E=[P.parent/x for x in ("angular","flux","radial","peak")]
def read(path):
    with open(path) as f:return list(csv.DictReader(f))
def chain():
    caps={}
    log=(B/'global.log').read_text().splitlines()
    for i in range(16):
        block=log[i*65:(i+1)*65]
        assert block[0]==f'shard={i} step=16'
        for m,line in enumerate(block[1:65],1):
            t,z,g=line.split()
            assert t=='m='+str(m)+('+' if m==64 else '') and z=='bins='+str(12 if m==1 else 6)
            assert caps.setdefault(m,Q(g[4:]))==Q(g[4:])<=Q('.0022')
    assert all(caps[m]<=Q('1.72e-7') for m in range(14,65))
    print('PASS 16 x 64 cap records and mass-free tail index')
    edges=[Q(0)]+[Q(1,2**i) for i in range(24,7,-1)]+[Q(i,256) for i in range(2,129)]
    assert len(edges)==145 and edges[-1]==Q(1,2) and edges==sorted(set(edges))
    spin=[0,10,20,30,40,50,60,65,70,78,85,90,95,100]
    bins={}
    for line in (B/'sectors.log').read_text().splitlines():
        *values,tag=line.split()
        id,m,j,a,k=map(int,values)
        assert j==(m+k if k<3 else m) and a==(100 if k!=3 else spin[m])
        assert len(tag)==9
        for i,status in enumerate(tag):
            key=m,k,16*i+id
            assert key not in bins and status in ('E','O')
            bins[key]=status
    assert set(bins)==set(product(range(1,14),range(4),range(144)))
    raw=read(B/'open.csv')
    opened=[]
    for (m,k,i),v in sorted(bins.items()):
        if v=='O':
            assert k<2 and m<=12
            opened.append((m,m+k,Q(spin[m],100),edges[i],edges[i+1],caps[m]))
    assert opened==[tuple(map(Q,r.values())) for r in raw]
    print('PASS',len(bins),'sector decisions, open',len(raw),'off-diagonal rows',sum(m<j for m,j,*_ in opened))
    left=[]
    keys=set()
    for line in (C/'barrier.log').read_text().splitlines():
        *vals,flag=line.split()
        idx,m,j,l,h=map(int,vals)
        assert 0<=idx<len(opened) and idx not in keys
        keys.add(idx)
        assert (m,j,Q(l,2048),Q(h,2048))==opened[idx][:2]+opened[idx][3:5]
        if flag=='O':
            assert m==j and m in (1,2)
            left.append((idx,m,j,Q(l,2048),Q(h,2048),Q(44 if m==1 else 62,100),Q('1.5e-6')))
        else:assert flag=='E'
    assert len(keys)==len(opened)==1401 and sorted(left)==[tuple(map(Q,t.values())) for t in read(C/'open.csv')]
    assert sorted((m,l*256,h*256) for _,m,j,l,h,*_ in left)==[(m,i,i+1) for m in [1,2] for i in range(73 if m==1 else 90,127)]
    print('PASS 1401 inputs to 91 outputs, no missing or duplicated key')
    for m in [1,2]:
        sig=Q(m*(73 if m==1 else 90),256)
        eps=Q('1.5e-6')/sig
        start=2/(9*eps)
        cost=4+8*eps/start+4*(eps/start)**2+(1+4/start**2)/(Q('1.0986')*sig)**2
        loss=2*eps*cost/((2*(1-eps**2)-Q(4,3))*start)
        omega=Q(m,2)
        high=(omega**2+omega**4/(m+Q(1,4))+Q('1.5e-6')**2)/sig**2-1
        assert loss<Q('1e-8') and high<3
        print('m',m,'delta >',float(-loss),'and <',float(high))
    assert Q(1.72440400089e-7)<Q(1.72440400090e-7)<=Q('1.72440400090e-7')<Q('1.72440400090661477061063485269570695e-7')
    assert Q(1.500000001e-6)>Q('1.5e-6')
    assert Q(1.7244e-7)<Q(1.72440400089e-7)<Q(1724405,10**13)
    assert Q(1999457,10**13)<Q(2e-7)<Q(2.00001e-7)
    print('PASS binary rate overlaps and cap scales')
U=1<<64
T=1<<20
tick=U//T
def charge(v):
    x,X,l,L,s,S,d,D=v
    blo=l*s*(U-2*X)//(2*X*U)
    bhi=-(-L*S*(U-2*x)//(2*x*U))
    # W(c)=1-b^2-c-[s+(2-2s-c)x]^2. Strictly decreasing throughout [0,1].
    # Each bracket is affine in x and increasing in s. Use exact integer comparisons.
    def locate(lower):
        a,b=(S,bhi) if lower else (s,blo)
        low,high=0,T
        while high-low>1:
            z=(low+high)//2
            val=2*(U-a)-z*tick
            f=a*U+(max if lower else min)(x*val,X*val)
            if (U*U-b*b-z*tick*U)*U*U>=f*f:low=z
            else:high=z
        return low if lower else high
    return blo,bhi,locate(True),locate(False)
def projection():
    sys.path.insert(0,str(E))
    import run
    args=run.arguments()
    rows=[None]*220479
    hdr=None
    unit_key=run.key(args)
    print('PASS regenerated C++ and payload digest',unit_key)
    nodes=(E/'nodes.txt').read_text().splitlines()
    tag,height,*seed=args[-1].splitlines()
    assert tag=='48' and len(height)==7*len(nodes)==7*14784
    assert ' '.join(seed).split()==(P.parent/'peak/max1.seed').read_text().split()
    for pos,row in enumerate(nodes):
        idx,x,y=map(int,row.split())
        assert idx==pos and 0<x<2**63 and 0<y<3*10**15
        value=0
        for c in height[pos*7:pos*7+7]:
            assert 0<=ord(c)-42<85
            value=value*85+ord(c)-42
        assert value==(y+50)//100
    print('PASS decoded every transmitted height digit, checked seed and signed count limits')
    for j in range(48):
        data=args[j].splitlines()
        assert int(data[0])==j and data[220:]==nodes[j::48]
        if hdr is None:hdr=data[1:217]
        assert hdr==data[1:217]
        words=[2*int(v) for v in data[218].split()]
        assert int(data[217])==len(words)==416
        assert all(Q(float(z))==z for z in words)
        encoded=data[219]
        assert all(42<=ord(c)<=126 for c in encoded)
        assert len(encoded)==16*len(range(j,len(rows),48))
        numeric=[words[(ord(a)-42)*85+ord(b)-42] for a,b in zip(encoded[::2],encoded[1::2])]
        rows[j::48]=[tuple(numeric[i:i+8]) for i in range(0,len(numeric),8)]
    assert len(set(rows))==len(rows)
    boxes={}
    for h in hdr:
        i,j,k,w,*r=map(int,h.split())
        boxes[i,j,k,w]=[v*tick for v in r]
    assert len(boxes)==216
    visits=Counter()
    minb=U
    minwidth=[U]*4
    with gzip.open(D/'open_leaves.csv.gz','rt') as f:
        next(f)
        for v,s in zip(rows,f,strict=True):
            i,part,path,cap,*r=map(int,s.split(','))
            assert tuple(r)==v and i==v[0]*256//U
            assert all(a<b for a,b in zip(v[::2],v[1::2]))
            minwidth=[min(val,b-a) for val,a,b in zip(minwidth,v[::2],v[1::2])]
            bl,bh,cl,ch=charge(v)
            assert 0<bl<bh and 0<=cl<ch<=T
            minb=min(minb,bl)
            for j in range(bl*32//U,(bh*32-1)//U+1):
                for k in range(cl*16//T,(ch*16-1)//T+1):
                    box=i,j,k,int(v[6]*20<U)
                    h=boxes[box]
                    seg=[*v[:2],max(bl,j*U//32),min(bh,(j+1)*U//32),max(cl*tick,k*U//16),min(ch*tick,(k+1)*U//16),*v[-2:]]
                    assert all(h[a]<=seg[a]<seg[a+1]<=h[a+1] for a in range(0,8,2)),(box,v,h,seg)
                    visits[box]+=1
    assert minb*100000>U
    print('PASS direct transport decoding and independent charge equation',len(rows),'leaves',len(visits),'hulls',sum(visits.values()),'fragments')
    print('minimum widths (2^-64)',minwidth,'minimum b lower bound',minb,'/ 2^64')
    print('PASS no gaps including c=0. All row coordinates exactly represented.')
if __name__=='__main__':chain();projection()
