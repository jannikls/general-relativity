"""Remote-only. Read raw decimal balls without any package Python imports."""
from fractions import Fraction as R
from pathlib import Path
from collections import defaultdict, Counter
from math import floor,ceil
from itertools import groupby
import csv,re,json
from flint import ctx,arb
ctx.prec=384
assert __debug__
P=Path
def read(name):return list(csv.reader(open(name)))[1:]
def ball(s):
    if s[0]!='[':return R(s),R(s)
    a,b=s[1:-1].split('+/-')
    m=R(a.strip() or '0');e=R(b)
    assert e>=0
    return m-e,m+e
def ub(s):return ball(s)[1]
def lb(s):return ball(s)[0]
def logs(deck,p):
    name='fine512' if p==512 and deck=='fine' else deck
    def rows(path):
        result={}
        for line in (P(path)/(name+'.log')).read_text().splitlines():
            if not line.startswith(f'ROW {p} '):continue
            k,val=line.split(' : ')
            idx,*key=map(int,k.split()[2:])
            assert idx not in result
            result[idx]=(tuple(key),val.strip())
        return result
    raw=rows('logs')
    if P('archived').exists():
        old=rows('archived')
        assert raw.keys()==old.keys()
        print('exact row strings vs sealed',name,p,sum(raw[j]==old[j] for j in raw),'/',len(raw))
    keys=[tuple(map(int,l.split())) for l in P('data',deck+'.txt').read_text().splitlines()]
    assert len(keys)==len(set(keys))==len(raw)
    table={}; rejected=[]
    for j,k in enumerate(keys):
        kk,line=raw[j]
        assert kk==k
        if 'ERROR' in line:
            assert (deck=='peaks' and 558<=k[0]<=720 and 'factor(E+gap,cut)' in line) or (deck in ['field','north'] and k[:2]==(0,5) and 'factor(E-gap,0)' in line)
            rejected.append(k)
        else:
            table[k]=re.findall(r'\[[^\]]+\]|\S+',line)
    assert len(rejected)=={'field':1,'north':1,'peaks':158}.get(deck,0)
    return table
cutoffs=[arb(i)/100 for i in [12,18,24,30,36,42]]
zone=[]
for j in range(256):
    x=((j+1)*arb.pi()/512).cos()
    assert all(x>c or x<c for c in cutoffs)
    zone.append(sum(x>c for c in cutoffs))
assert zone==[6]*185+[5]*10+[4]*11+[3]*10+[2]*10+[1]*10+[0]*20
print('384-bit lower-cosine classification',Counter(zone))
spans=list(range(5400000,6000000,60000))
def up(x):return ceil(10**6*x)
def down(x):return floor(10**6*x)
def build(p):
    jobs=['axis','peaks','summit']+(['field'] if p==256 else ['north','south','east','west'])
    gain=[[R(0)]*256 for _ in spans];direct=[R(0)]*10
    parts=defaultdict(list); retained=set()
    for name in jobs:
        for key,row in logs(name,p).items():
            m,l,x,y,order,N,rho,np,z0,z1,r=key
            if name=='peaks' and m>=558 or name in ('field','north','south','east','west') and m==0 and l in (4,5):continue
            assert (z0,z1)==(5400000,6000000) and r>10 and rho>10 and N%2==0 and np<256
            assert 2*10*(z0+z1)>(r+R(100,r))*(z1-z0)*2 # enough even with sec(pi/12) < 2
            assert lb(row[0])>=0 and ub(row[0])<R(1,2) and ub(row[1])<(R(1,100000) if m==l>=165 else R(1,5000))
            assert int(row[2]) in range(1,600) and int(row[3]) in range(2,1000,2) and ub(row[4])<R(1,1000)
            parts[m,l].append((x,y))
            first=256
            if (l==m and 2<=m<=100) or (l==m+1 and 2<=m<=18):
                retained.add((m,l))
                first=0 if m<=28 else 145 if m<=56 else 190
            items=iter(row[5:])
            for k in range(10):
                charge=ub(next(items)); assert charge>=0
                direct[k]+=charge
                for j in range(first,256): gain[k][j]+=max(0,lb(next(items)))
            assert next(items,None)==None
    assert len(retained)==116 and len(parts)==1955 and sum(map(len,parts.values()))==2098
    for (m,l),intervals in parts.items():
        end=275 if l==m>=165 else 290
        t=-min(32*m,end)
        for x,y in sorted(intervals):
            assert t==x<y
            t=y
        assert t==end
    assert sorted(parts)==[tuple(map(int,s.split())) for s in P('data/wings.inc').read_text().splitlines()]
    print(p,'direct pairs',len(parts),'retained',len(retained),'bands',sum(map(len,parts.values())))
    fine,rest,low,wings=[logs(n,p) for n in ('fine','rest','low','wings')]
    result=[]
    for i,x in enumerate(spans):
        y=x+60000
        other=R(0);deg=[];groups=defaultdict(list);hi=[R(0)]*7;ng=0
        for m,l in parts:groups[m].append((l,l))
        for (z,w,m,l,h),v in low.items():
            if z<=x and y<=w:
                assert 1<=m<=7 and l<=h<=91
                groups[m].append((l,h))
                other+=sum(map(ub,v))
        for (z,w,l,h),v in rest.items():
            if (z,w)==(x,y):
                deg.extend(range(l,h))
                assert not l<92<h
                other+=ub(v[0])+ub(v[1])+(ub(v[2]) if l>=92 else 0)
        assert sorted(deg)==list(range(2,840))
        inf=0;offset=Counter()
        for (z,w,b,q,k,K,n,mesh,S,F,a),v in fine.items():
            if not (z<=x and y<=w):continue
            assert mesh%2==0 and 80<=mesh<=6144 and n>0
            ng+=1
            if not q:
                assert (b,k,K,S)==(3401,0,-1,620)
                inf+=1
                assert (1+arb(1)/b)**4*arb(v[1]).exp()<1
            else:
                assert b>=8 and b<=q<=3400
                for m in range(b,q+1):
                    groups[m].append((m+k,14*m-1 if K<0 else m+K))
                    minS=next(c for r,c in [(8,255),(10,290),(12,350),(15,420),(37,480),(1169,530),(3400,620)] if m<=r)
                    assert m*S>=b*minS
            offset[k if q else -1]+=ub(v[0])
            assert len(v)==(12 if b>=150 and K>=0 else 6)
            for u in range(7):
                h=ub(v[u+5]) if u and len(v)==12 else ub(v[0])
                assert 0<=h<=ub(v[0])+R(1,10**8)
                hi[u]+=h
        assert inf==1 and ng==151 and sorted(groups)==list(range(3401))
        for m,cells in groups.items():
            expected=max(m,2)
            for left,right in sorted(cells):
                assert left==expected<=right
                expected=right+1
            assert expected==(15 if m==0 else 92 if m<8 else 14*m)
        if x==5820000:print('third grouped contributions k=0,1,2,infinite',*[up(offset[j]) for j in (0,1,2,-1)])
        ext=wings[x,y]
        assert sum(map(lb,ext[1:]))<=ub(ext[0]) and sum(map(ub,ext[1:]))>=lb(ext[0])
        F=list(map(down,gain[i]));H=list(map(up,hi));D,O,T=map(up,[direct[i],other,ub(ext[0])])
        print('BUDGET',p,x,min(F),H,D,O,T)
        result.append((F,H,D,O,T))
    return result
def bridge():
    a,b=build(256),build(512)
    records=[]; full=[]
    for i,x in enumerate(spans):
        F=list(map(min,zip(a[i][0],b[i][0])));H=list(map(max,zip(a[i][1],b[i][1])))
        D,O,T=map(max,zip(a[i][2:],b[i][2:]))
        pairs=[[min(F[j] for j in range(256) if zone[j]==u),H[u]] for u in range(7)]
        net=[f-H[z]-D-O-T for f,z in zip(F,zone)]
        for j in range(256):full.append([x,j,zone[j],F[j],H[zone[j]],net[j]])
        j=net.index(min(net))
        records.append([[2*x,2*(x+60000),F[j],D,H[zone[j]],O,T,net[j]],pairs])
        print('PAIR',x,'binding panel',j,'unpaired',min(F)-H[0]-D-O-T,'paired',net[j], 'zone nets',*[u-v-D-O-T for u,v in pairs])
    records.reverse()
    assert records==json.loads(P('data/ledger.json').read_text())
    assert full==[list(map(int,r)) for r in read('data/latitude.csv')]
    print('PASS 70 paired minima 2560 closed panel budgets, both raw precisions')
    return [r for r,z in records]
def chart(n,scale):return R(2*n*scale,n*n+scale*scale)
def check():
    cap=read('prior/cover.csv')
    old=[]
    for name in ['half','bridge','budget']:
        old+=json.loads(P('prior',name+'.json').read_text())[::-1]
    assert len(old)==270
    rows=[]
    for label,seq in [('Bridge',bridge()),('Previous',json.load(open('prior/D.json'))),('Middle',json.load(open('prior/C.json'))),('Lower',json.load(open('prior/B.json')))]:
        for l,r,g,d,h,o,t,f in seq:
            rows.append([label,chart(r,2000000),min(R(1,2),chart(l,2000000)),1,g,d,h,o,t,0,f])
    assert len(rows)==36 and len(cap)==274
    assert chart(l,2000000)>R(1,2)
    print('Lower raw last chart image',chart(l,2000000),'eligible through 1/2')
    for j,r in enumerate(cap):
        l,h,g,d,s,o,t,f,n,c,total=map(int,r[5:])
        if j<270:assert [l,h,g,d,s,o,t,f]==old[j]
        assert int(r[0])==j+1 and R(r[2])==chart(h,1000) and R(r[3])==chart(l,1000)
        assert n>=0 and R(c,10**6)*R(h*h-1000000,4000000)**2<=R(n,10**9)
        assert f+c==total and int(r[4])==(j<273)
        if c:print('CREDIT',37+j,'nano',n,'micro',c)
        rows.append(['Cap' if j>=270 else 'Upper+credit' if c else 'Upper',max(R(1,2),R(r[2])),R(r[3]),int(r[4]),g,d,s,o,t,c,total])
    assert len(rows)==310 and sum(k[-2]>0 for k in rows)==16
    for i,data in enumerate([read('data/cover.csv'),read('data/previous.csv'),read('prior/Middle.csv')]):
        assert len(data)==310-10*i
        for k,r in enumerate(data):
            assert int(r[0])==k+1 and r[1:]==list(map(str,rows[k+10*i])),(i,k,r)
    def contiguous(rs,show=False):
        assert len(rs)==310
        prev=R(12,37); total=0
        for k,(source,x,y,closed,g,d,s,o,t,c,f) in enumerate(rs,1):
            assert x==prev and x<y<=1 and closed==(k!=310)
            assert g+c==f+d+s+o+t and f>=13296 and min(g,d,s,o,t,c)>=0
            if show:print('ROW',k,source,x,y,'closed',closed,'gap',x-prev,'floor',f)
            total+=y-x;prev=y
        assert prev==1 and total==R(25,37)
    contiguous(rows,True)
    for name,group in groupby(rows,lambda r:r[0].split('+')[0]):
        g=list(group);print('BLOCK',name,len(g),g[0][1],g[-1][2],min(r[-1] for r in g))
    thirds=[r for r in rows if r[1]<R(1,3)<r[2]]
    assert thirds==[rows[2]] and thirds[0][-1]==1867073
    assert rows[0][1]==R(12,37) and rows[9][2]==rows[10][1]==R(135,377)
    assert min(r[-1] for r in rows[:10])==1187196
    weakest=[(j+1,r[1],r[2]) for j,r in enumerate(rows) if r[-1]==13296]
    assert weakest==[(j,R(80,89),R(31800,35281)) for j in [weakest[0][0]]]
    assert R(1,3)-rows[0][1]==R(1,111) and rows[9][2]-rows[0][1]==R(471,13949)
    print('PASS 309 seams, minimum',weakest,'covered percent',R(2500,37),float(R(2500,37)))
    for sign in (-1,1):
        for j in range(1,310):
            v=rows[j][1]; rows[j][1]+=R(sign,10**100)
            try:contiguous(rows)
            except AssertionError:pass
            else:raise RuntimeError('escaped bad seam')
            finally:rows[j][1]=v
        print('REJECTED 309/309 seam shifts',sign,'* 10^-100')
    for k,i in [(309,3),(0,1),(2,-1),(309,-2),(10,5)]:
        rows[k][i]+=1
        try:contiguous(rows)
        except AssertionError:print('REJECTED row/field increment',k+1,i)
        else:raise RuntimeError('escaped increment')
        finally:rows[k][i]-=1
if __name__=='__main__':check()
