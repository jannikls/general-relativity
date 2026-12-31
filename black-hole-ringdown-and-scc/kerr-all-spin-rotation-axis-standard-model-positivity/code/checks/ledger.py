"""Covariance calculation. Run from an isolated archive. No package imports."""
import re, csv, sys, math
from fractions import Fraction as R
from pathlib import Path
if not __debug__: raise SystemExit("use ordinary Python")
def lean(m): return Path("lean",m+".lean").read_text()
def nums(s): return list(map(int,re.findall(r'\d+',s)))
def tuples(s): return [nums(x) for x in re.findall('⟨([0-9 ,]+)⟩',s)]
def data(name): return [list(map(R,x)) for x in list(csv.reader(open("data/"+name+".csv")))[1:]]
def records(d,n):return [s.split() for s in (d/(n+'.txt')).read_text().splitlines()]
low,more=data("cover"),data("weyl")
md=[list(map(R,s.strip('| ').split('|'))) for s in Path('COVER_TABLE.md').read_text().splitlines() if re.match(r'^\| \d',s)]
rows=tuples(lean("PoleTable"))
assert len(low)==65 and len(more)==40 and len(rows)==len(md)==105
for i,(idx,l,h,y,g1,g2,p1,p2,w1,w2,*bounds) in enumerate(low):
    assert i==idx and (l,h)==(R(i,200),min(R(12,37),R(i+1,200)))
    assert rows[i]==[7400*l,7400*h,y,g1,g2,p1,p2,w1,w2] and min(rows[i])>=0
    assert bounds==[y-g1-g2-p1-p2-n*(w1+w2) for n in (0,1,3,5)]
    assert md[i]==[i,l,h,y,g1+g2,p1+p2,w1+w2,*bounds[1:]]
for n in range(7):
    b,j=min((r[2]-sum(r[3:7])-n*sum(r[7:]),i) for i,r in enumerate(rows[:65]))
    assert b==[40507530,35278259,30048988,24819717,17821822,8876542,-68738][n]
    print('low',n,b,'row',j)
for j,(idx,l,h,u,v,c) in enumerate(more):
    assert j==idx and (l,h)==(R(j+64,200),R(j+65,200))
    assert rows[j+65]==[7400*l,7400*h,0,0,0,0,0,u,v] and min(u,v)>=0
    assert c==math.ceil((u+v)/(l**3+l**5))<= (148000000 if j<24 else 80000000)
    assert md[j+65]==[j,l,h,u+v,c]
for x in [0,24]:print("supplement",x,max((int(r[-1]),j) for j,r in enumerate(more) if j>=x))
a=R(165,557); b=R(12,37)
assert low[59][1]<a<low[59][2] and b-a==R(579,20609) and b**6*(1+b*b)**3<1
print("seam",a,b,b-a,"length",b+1-a-(b-a))
# Decimal upper bound for pi certified via alternating Taylor polynomials at 3.14159...
pi=R(314159265358979323846264338328,10**29)
def sinpol(x,n): return sum((-1)**k*x**(2*k+1)/math.factorial(2*k+1) for k in range(n+1))
assert sinpol(pi,28)<0 and sinpol(R(314,100),13)>0
# e > 2.71828, so 1-U < 2/(2.71828^35+1)
delta=2/(1+R(271828,100000)**35)
assert sum(R(1,math.factorial(k)) for k in range(11))>R(271828,100000)
def credit(d):
    spec=[tuple(map(R,x[:5])) for x in records(d,'ang0')+records(d,'angx0')]
    assert len(spec)==747 and spec[0][0]==R(1,5) and spec[-1][1]==40
    assert all(s[0]<s[1]==t[0] for s,t in zip(spec,spec[1:]))
    spec.append((R(40),math.inf,R('4.9907'),R('5.0512'),R('.9603')))
    jobs,gain,cr,neg,charges=[records(d,k) for k in ('jobs','gain','credit','negative','charges')]
    assert len(jobs)==len(gain)==10010 and len(cr)==len(neg)==65 and len(charges)==170
    margin=[]; missed=[]; counted=0; freq=[R(k,100) for k in [*range(32,150),*range(150,223,2)]]
    import bisect
    starts=[s[0] for s in spec]
    for i,(_,a,b,y,g,g2,*_) in enumerate(low):
        slope=(1+a*a)**3/(1-a*a)
        total=0;used=0
        for j,(u,v) in enumerate(zip(freq,freq[1:])):
            k=i*154+j
            rec=list(map(int,jobs[k]))
            assert [R(m,n) for m,n in zip(rec[:8:2],rec[1:8:2])]==[a,b,u,v]
            assert R(314,100)*(4*u/b**2-2*b*R(37,35))>35
            assert R(37,35)*max(2*b,2*v*R(37,72))<3
            left=u/b; right=v/a if a else math.inf
            cells=spec[bisect.bisect_right(starts,left)-1:bisect.bisect_right(starts,right)]
            assert cells[0][0]<=left and cells[-1][1]>=right
            assert rec[-2:] == [math.floor(min(x[2] for x in cells)*10000)-1,math.floor(max(x[3] for x in cells)*10000)+2]
            if gain[k]==['fail','radius']: missed.append(k);continue
            val,upper,radius=map(R,gain[k]); assert val<=upper and radius>=0
            # 17-digit roundtrip, use a separate conservative relative pad
            D=val-abs(val)*R(1,10**15)
            if D>delta*(D+2):
                used+=1
                total+=(v-u)*u*(D-delta*(D+2))*(math.floor(min(x[4] for x in cells)*10**9)-1)
        # Square the desired inequality instead of rounding a square root.
        z=total/(2*pi*pi)
        assert z>0 and z*z*slope>=y*y
        margin.append(math.isqrt(int(z*z*slope*10**18))-int(y)*10**9)
        assert list(map(R,cr[i]))[:4]==[i,a,b,used] and list(map(R,cr[i][4:]))==[y,y]
        assert list(map(R,neg[i]))==[i,a,b,used,g,g2]
        counted+=used
    for j,c in enumerate(charges):
        idx,l,h,s,u,v,w=map(R,c); k=j//2 if j<130 else j-65
        r=rows[k]
        assert s==(2 if j<130 and j%2 else 1) and idx==k and [7400*l,7400*h]==r[:2]
        assert u+v==w and [u,v]==(r[5:7] if s==2 else r[7:9])
    assert len(missed)==6 and counted==9874
    print(d,"positive",counted,"fail",missed,"min slack in nano-units >=",min(margin)/1e9,flush=True)
def chain(pairs,n,m):
    for l,h in pairs:
        assert n==h>l
        n=l
    assert n==m
def higher():
    repair=lean('Ledger')
    spans=lambda s:[nums(x) for x in re.findall(r'⟨(\d+, *\d+), *\[',s)]
    chain(spans(repair),13200000,11760000)
    r=tuples(repair); assert len(r)==24*256
    assert all(y+h-d-p>=max(563799+w,192369+3*w) for y,h,d,p,w in r)
    rr=[y+h-d-p for y,h,d,p,w in r[::256]]
    assert min(rr)==752044
    pt=lean('PhotonTable'); chain(spans(pt),11760000,10080000)
    ps={k:nums(v) for k,v in re.findall(r'def (entry\d+) : Row := ⟨([^⟩]+)',pt)}
    bands=re.findall(r'\[(entry\d+(?:, entry\d+){4})\]',pt); assert len(bands)==len(spans(pt))==len(ps)//5
    for x,h,d,o,p,w,u,v in ps.values():assert x+h+o-d-p==u+w==v+3*w and u>=673694 and v>=430986
    pp=[x+h-d-p-5*w for x,h,d,o,p,w,u,v in [ps[t.split(', ')[3]] for t in bands]]
    rt=lean('RealTable'); chain(spans(rt),10080000,8560000)
    rs=tuples(rt); assert len(rs)==4*len(spans(rt))
    for g,d,h,o,t,p,w,u,v in rs:assert g-d-h-o-t-p==u+w==v+3*w and u>=1272998 and v>=771528
    aa=[u-4*w for *_,w,u,v in rs[3::4]]
    bridge=tuples(lean('Bridge')); assert len(bridge)==8
    chain([x[:2] for x in bridge],8560000,7480000)
    for l,h,g,d,x,y,z,b in bridge:assert g-d-x-y-z==b
    vals=[min(rr)-740000,min(pp),min(aa),min(x[-1] for x in bridge[:4])-1028000,min(x[-1] for x in bridge[4:])-734000]
    print("Repair panels, Photon rows, RealSum rows",len(r),len(ps),len(rs))
    t=[nums(s) for s in (lean('Extension')+lean('Budget')).splitlines() if '⟨⟨' in s]
    assert len(t)==270
    chain([x[:2] for x in t],3740,1040)
    last=[];needs=[]
    for i,x in enumerate(t):
        l,h,old,d,j,k,m,z,g,f,*cost=x
        assert old-d-j-k-m==z and g-d-j-k-m==f and g>=old
        p,w=sum(cost[:4]),sum(cost[4:8]); u,v=cost[8:]
        assert f-p==u+w==v+3*w and u>=10339 and v>=9387
        price=w
        if f-p-5*w<8435:
            assert l>=3700 and R(2000*l,10**6+l*l)<R(13,25)
            needs.append(i);price=80000
        last.append((u,v,f-p-5*price))
    print("270 minima and indices",*[min((x[j],i) for i,x in enumerate(last)) for j in range(3)],"reserve",needs)
    vals.append(min(x[2] for x in last))
    ep=lean('Endpoint'); cp=lean('CapMatter')
    def lut(s,k):return dict((int(x),int(y)) for x,y in re.findall(r'\| (10\d\d) => (\d+)',s.split('def '+k+' ')[1].split('| _')[0]))
    cap=tuples(ep)[:4];chain([x[:2] for x in cap],1040,1000)
    bounds=[]
    for l,h,g,d,x,y,z,b in cap:
        c=lut(ep,'credit')[l];p=lut(cp,'bonus')[l]
        assert (h*h-10**6)**2*c<=16*10**9*lut(ep,'nano')[l] and (h*h-10**6)**2*p<=16*10**9*3103
        assert g-d-x-y-z==b
        bounds.append(b+c+p-1555-5*565)
    vals.append(min(bounds))
    assert vals==[12044,186163,1144972,805891,296387,8435,329111],vals
    print("upper five, millionths",vals)
    spins=[R(4_000_000*n,4*10**12+n*n) for n in (13200000,11760000,10080000,8560000,8000000,7480000)]
    assert spins==[R(165,557),R(3675,11117),R(6300,16501),R(2675,6037),R(8,17),R(18700,37469)]
    assert R(8,25)<b0<spins[1] and R(11,25)<spins[3]<spins[5]<R(13,25)
b0=R(12,37)
higher()
for s in sys.argv[1:]:credit(Path(s))
if len(sys.argv)<2:raise SystemExit('missing evidence')
print('INDEPENDENT_LEDGER_OK')
