"""Re-use only the submitted chart engine here, independently test its tails
and compute attachments and cell cover directly from unprinted charts."""
import sys,csv,itertools
from pathlib import Path
from multiprocessing import Pool
import models,chain,core
from core import C,R,P,ctx,I
from flint import fmpq
from math import prod
scale=10**10
orig=models.tail
def test_tail(D,N,k,detail,cd):
    global evidence
    M,E=orig(D,N,k,detail,cd)
    assert k==6
    m=core.asym(D,k,cd)
    B=1/R(N+1).sqrt()
    assert M.contains(P(m)(B)) or M.overlaps(P(m)(B))
    e=E/B
    assert e>0 and e< -m[1].real/3
    x,y,z,v,r,t=D
    # expand next M directly, majorize unretained binomial series
    T=P([0,1])
    U=1+x*T**2+y*T**4
    V=-2+z*T**2+v*T**4
    H=1+r*T**2+t*T**4
    nxt=P([1])
    remainder=R(0)
    for j in range(1,7):
        a=m[j]
        for l in range(11):
            nxt+=a*T**(j+2*l)
            a=-a*(j+2*l)/(2*l+2)
        remainder+=abs(a)*B**(j+20)/(1-3*B**2)
    res=H+P(m)*(V+U*nxt)
    assert all(res[i].contains(0) for i in range(8))
    def norm(p):return sum(abs(p[i])*B**i for i in range(p.degree()+1))
    u=norm(U)
    err=sum(abs(res[i])*B**(i-2) for i in range(8,res.degree()+1))+u*norm(P(m))*remainder
    # Compute gain without the Diff formula, subdividing [0,B].
    def prove(l,h,depth):
        s=l.union(h)
        assert s.contains(l) and s.contains(h)
        j=1/(1+s*s).sqrt()
        a=P(m[1:])
        L=-s*(z+s*s*v)-j*a(s*j)-s*(x+s*s*y)*P(m)(s*j)
        V=a(s)+s*(x+s*s*y)*P(m)(s)
        gain=(2*(L-V).real+s*(abs(L)**2-abs(V)**2))/(abs(1+s*L)+abs(1+s*V))
        if (1+s*L).real>u*e*B and err<e*(gain-u*e):
            return (err/(e*(gain-u*e))).upper()
        assert depth<12,(N,depth,s,err,e,gain,u)
        mid=((l+h)/2).mid()
        return max(prove(l,mid,depth+1),prove(mid,h,depth+1))
    ratio=prove(R(0),B,0)
    evidence=[N,ratio,e.upper(),cd[4].imag.lower()]
    return M,E
def rowcheck(row):
    models.tail=test_tail
    ctx.prec=128
    b=chain.readrow(row)
    l,h=map(int,row[:2])
    s=(R(l)/scale).union(R(h)/scale)
    a=b[2]
    rad=abs(s-a).upper()
    for j in [l,h]:
        assert s.contains(fmpq(j,scale)) and (a+R(0,rad)).contains(fmpq(j,scale))
    w,A,p,q,g,r,t=b[3:10]
    mx=abs(w)+rad*abs(p)+r
    ma=abs(A)+rad*abs(q)+r*abs(g)+t
    mc=mx*(abs(a)+rad)
    L=2*(1+2*mc)
    U=2+R(12)/44+R(10)/44**2
    # actual panel bound for angular n >=45
    X,V=models.setup((a,rad,w,A,p,q,g,r,t))
    _,ang=models.data(X,V)
    alpha=(abs(ang[2].enclosure())+abs(ang[3].enclosure())/44+U*L)/22
    assert alpha<1
    assert evidence[-1]>0
    return b, [*evidence,alpha.upper(),ma.upper(),mc.upper()]
def read(n):
    rows=list(csv.reader(open(core.ROOT/f'path{n}.csv')))
    assert all(int(x[3])==n and len(x)==17 for x in rows)
    # record 128-bit computation without decimal roundtrip by exact dyadics
    out=[]
    for row in rows:
        try:b,e=rowcheck(row)
        except Exception:
            print(n,row[:5],flush=True)
            raise
        def encode(x):
            if isinstance(x,int):return x
            if isinstance(x,C):return [encode(x.real),encode(x.imag)]
            assert x.is_exact()
            return tuple(map(int,x.man_exp()))
        out.append(list(map(encode,(*b,*e))))
    return out
def load(raw):
    def decode(x):
        if isinstance(x,list):return C(*map(decode,x))
        if isinstance(x,tuple):return R(x)
        return x
    return [[list(map(decode,b)) for b in rows] for rows in raw]
def loc(b,s):
    t=s-b[2]
    return b[3]+t*b[5],b[4]+t*b[6]
def fit(c,d,s):
    a,b=loc(c,s)
    A,B=loc(d,s)
    x=c[8]*c[10]
    return max(((abs(a-A)+x)/d[8]).upper(),((abs(b-B-d[7]*(a-A))+abs(c[7]-d[7])*x+c[9]*c[11])/d[9]).upper())
def run(T):
    assert [len(t) for t in T]==[100,100,100,101,125,267,263,175]
    assert sum(map(len,T))==1231
    charts=sum(T,[])
    for k,name in enumerate('Q q N tail_ratio e ImP angular_ratio maxA maxc'.split(),10):
        print(name,min(b[k] for b in charts),max(b[k] for b in charts))
    print('J range',min(int(row[4]) for i in range(8) for row in csv.reader(open(core.ROOT/f'path{i}.csv'))),max(int(row[4]) for i in range(8) for row in csv.reader(open(core.ROOT/f'path{i}.csv'))))
    assert max(b[10] for b in charts)<R('.678357')
    assert max(b[11] for b in charts)<R('.076944')
    assert max(b[13] for b in charts)<R('.998329')
    assert min(b[15] for b in charts)>R('.08953')
    ratios=[]
    for branch in T:
        assert branch[0][0]==0 and branch[-1][1]==9990000000
        b=branch[0]
        assert b[1]>=100
        assert abs(loc(b,R(0).union(R('1e-8')))[1]-4)+abs(b[7])*b[8]+R('1e-6')<b[9]
        for c,d in zip(branch,branch[1:]):
            assert c[1]==d[0]
            s=R(c[1])/scale
            ratios.append(min(fit(c,d,s),fit(d,c,s)))
    print('joins',len(ratios),'worst',max(ratios))
    assert len(ratios)==1223 and max(ratios)<R('.652755')
    edges=sorted({v for b in charts for v in b[:2]})
    assert len(edges)==958
    gaps=[]; outside=[]; sep=[]; count=0
    for (l,h),row in zip(zip(edges,edges[1:]),list(csv.reader(open(core.ROOT/'panels.csv')))[1:],strict=True):
        assert [l,h]==list(map(int,row[:2]))
        s=(R(l)/scale).union(R(h)/scale)
        assert s.contains(fmpq(l,scale)) and s.contains(fmpq(h,scale))
        roots=[]
        for n,branch in enumerate(T):
            b,=[x for x in branch if x[0]<=l<h<=x[1]]
            w=loc(b,s)[0]+core.box(b[8]*b[10])
            assert w.real>0 and w.imag<0
            if l==0:
                assert w.real>R('.08') and w.real<R('.48') and w.imag>R('-1.80') and w.imag<R('-.04')
                if n:assert roots[-1].imag>w.imag
            roots.append(w)
        for x,y in itertools.combinations(roots,2):
            d=x-y
            m=max(abs(d.real).lower(),abs(d.imag).lower())
            assert m>0
            sep.append(m)
            count+=1
        g=abs(roots[5]-roots[6]).lower()
        gaps.append(g)
        if l<8950000000 or h>9010000000:outside.append(g)
    print('cells',len(gaps),'pairs',count,'least coordinate separation',min(sep),'gap',min(gaps),'off band',min(outside))
    assert count==26796 and min(sep)>R('.0177012')
    assert min(outside)>R('.067') and min(gaps)>R('.06662')
if __name__=='__main__':
    with Pool(8) as p:raw=p.map(read,range(8))
    ctx.prec=200
    run(load(raw))
