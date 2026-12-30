"""Offline rational replay using just the Python standard library."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb,factorial as fac,prod
import hashlib,sys,os,re
if not __debug__:raise SystemExit('Run with assertions enabled')
sys.dont_write_bytecode=True
os.chdir(Path(__file__).resolve().parent)
from formal import formal,rows,digest
d=Path('results')
m=Path('metric')
def get(k,t=None):
    a=rows(d/(k+'.txt'))
    return a if not t else [x for x in a if x[0]==t]
def sign(i):return (-1)**i
def dbl(i):return prod(range(i,0,-2))
def choose(i,k):return comb(i,k) if 0<=k<=i else 0
def weight(l):return (l-1)*l*(l+1)*(l+2)
def tau(ls,B):
    n=sum(ls)
    assert min(ls)>=2 and n%2==1 and 2*max(ls)<n
    u=Q(2,3*dbl(n))
    for l in ls:
        u*=Q(fac(l-2),dbl(2*l-1)*fac((n-2*l-1)//2))
    a,b,c=map(weight,ls)
    return u*(a+b+(c if B else -c))
def solid(l,m,B):
    # Reconstruct the monic polynomial via the ordinary associated Legendre recurrence.
    a=abs(m)
    coeff={l-a:Q(1)}
    for j in range(l-a,1,-2):
        coeff[j-2]=Q(-j*(j-1),(l-a-j+2)*(l+a+j-1))*coeff[j]
    alpha=sign((l-a)//2)
    if B:
        val=sum(coeff.values())
        der=sum(i*c for i,c in coeff.items())
        alpha=(-1/(m*val) if m else 2/der)*Q(l+1,2)
    return alpha*Q(fac(l)*(sign(a) if m<0 else 1),comb(2*l,l-a))
def contraction(ls,ms,B):
    # Extract the polarized determinant from the three binomials.
    a,b,c=ls
    assert sum(ms)==0
    A,H,C=a+b-c,a+c-b,b+c-a
    z=0
    for j in range(A+1):
        k=a-ms[0]-j
        t=b-ms[1]-A+j
        if k<0 or t<0:continue
        z+=sign(j+k+t)*choose(A,j)*choose(H,k)*choose(C,t)
    return (-4 if B else 4)*(-2)**((a+b+c-3)//2)*z*prod(solid(l,m,B or i==2) for i,(l,m) in enumerate(zip(ls,ms)))
def flux(T,v,t):return [-48*T*x*t for x in v]
def verify():
    if Path('SHA256SUMS').exists():
        sums={n:h for h,n in rows(Path('SHA256SUMS'))}
        assert sums=={str(p):digest(p) for p in Path('.').rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts}
    checks=Path('records.sha256')
    for h,k in rows(checks):assert digest(Path(k))==h,k
    labels=rows(m/'low')+rows(m/'high')
    assert labels[:18]==rows(Path('exterior/cases'))
    flow=get('flow','static')
    assert len(flow)==len(labels)==39
    assert [r[:10] for r in flow]==get('angular','static')
    assert [x[1:5]+x[7:10] for x in flow[:32]]==get('early')
    assert get('flow')[-1]=='static=117 dynamic=36 dipole_free=9 force_mutated=83 equality_checks=5991 arb256_rad<2^-110 arb512_rad<2^-360'.split()
    assert get('angular')[-1]=='rows 39 free 9 force 83 triangles 107 forbidden 121 extra 8 enclosures 17143'.split()
    channels={};powered=set();zero=empty=0;free=[]
    for i,(r,legs) in enumerate(zip(flow,labels)):
        assert r[1:4]==legs and r[10:]==['heat=0','work=0']
        ls=[int(x[1]) for x in legs];ms=[int(x[2:]) for x in legs];B=legs[0][0]=='B'
        k=legs[0][0]+''.join(map(str,ls))
        assert channels.setdefault(k,r[5])==r[5]
        T,t=contraction(ls,ms,B),tau(ls,B)
        assert [T,t]==list(map(Q,r[4:6]))
        f=flux(T,[Q(x,4) for x in ms],t)
        assert f==list(map(Q,r[7:10]))
        zero+=f.count(0);empty+=not any(f)
        if any(f):powered.add(k)
        dip=not B and any(abs(ls[j]-ls[2])==1 and abs(ms[j]+ms[2])<=1 for j in [0,1])
        assert int(r[6])==int(not dip and any(f))
        if i<18 and r[6]=='1':free.append(i+1)
    assert len(channels)==15 and set(channels)==powered and (zero,empty)==(34,5)
    assert free==[2,5,6,7,10,11,12,16,18]
    print('117/117 stationary components, 83 nonzero, 39 rows, 15 channels, 9 early dipole-free rows')
    expected={f'{typ}{a}{b}{c}' for a in range(2,9) for b in range(a,9) for c in range(2,9) if b-a<c<a+b and (a+b+c)%2 for typ in 'EB' if typ=='E' or b<=c}
    tri=get('angular','triangle');extra=get('angular','extra')
    assert len(tri)==len(expected)==107 and {r[1] for r in tri}==expected
    assert sum(k[0]=='E' for k in expected)==75
    assert [r[:4] for r in tri]==get('flow','triangle')
    assert len(extra)==8
    for r in tri+extra:
        k=r[1];B=k[0]=='B'
        a,b,c=ls=list(map(int,k[1:] if r[0]=='triangle' else k[1:].split('.')))
        ms=[a,c-a,-c] if r[0]=='triangle' else [-a,a-c,c]
        v=[2,-5,3] if r[0]=='triangle' else [-7,2,5]
        T,t=contraction(ls,ms,B),tau(ls,B)
        assert T and [T,t]==list(map(Q,r[2:4])) and flux(T,v,t)==list(map(Q,r[-3:]))
    print('107/107 allowed channels through degree eight, 8 further allowed cases, 121 forbidden checks recorded')
    ref=get('refine','edge')
    assert get('refine','verified')==[['verified',n,'rad256<2^-80','rad512<2^-320'] for n in ('384','84')]
    probes={};ordinary=[];charges=[];key=None
    for r in get('metric'):
        if r[0]=='probe':
            assert key is None
            key=tuple(r[1:])
        if r[0]=='J':
            if key:assert r==['J','E22,B3-2',key[0]]
            else:charges.append(r)
        if r[0]=='edge':
            if key:
                assert key not in probes
                probes[key]=r[2:];key=None
            else:ordinary.append(r)
    assert key is None and charges==get('refine','J')
    assert get('metric','verified')==[['verified','72']]+[['verified',n,'rad256<2^-80','rad512<2^-320'] for n in ('576','84')]
    bulk=rows(m/'bulk.dat')
    assert len(bulk)==48 and len(ordinary)==len(ref)==39
    source=[];points=[];key=None
    for r in get('bulk'):
        if r[0]=='probe':key=r[1:]
        if r[0]=='edge':
            (points if key else source).append((key or [])+r[2:]);key=None
    assert source+points==bulk
    for i in range(39):
        grids=[bulk[i],ref[i][2:],ordinary[i][2:]]
        assert len({tuple(g[:9]) for g in grids})==3
        assert all(g[-3:]==flow[i][7:10] for g in grids)
    for r in source+[p[2:] for p in points]+[x[2:] for x in ref+ordinary]+list(probes.values()):
        assert len(r)==12
        vals=list(map(Q,r))
        for i in range(3):assert vals[i]+vals[6+(i+1)%3]-vals[6+(i+2)%3]==vals[i+9]
    q0=Q(512,105);pole=Q(48,5)
    assert (Q(-1024,105)-q0)/48==Q(-32,105)
    assert Q(8,45)+pole/6==Q(16,9)
    assert get('angular','spin')==['spin 512/105 -32/105 48/5 16/9'.split()]
    assert len(probes)==16 and {k:v[-1] for k,v in probes.items()}=={tuple(r[1:3]):r[3] for r in get('angular','probe')}
    for k,r in probes.items():
        q,p=map(Q,k)
        f=Q(4096,1575)+(q-q0)*(Q(8,45)+p/6)
        assert [0,-f,f]==list(map(Q,r[-3:]))
    for r in points:assert probes[tuple(r[:2])][-3:]==r[-3:]
    assert probes['-1024/105','48/5'][-1]=='-4096/175'
    assert len(get('terminal'))==43 and get('terminal')[-1]==['terminal','pairs','42']
    print('Three stationary grids, terminal decomposition, 16 charge/pole probes and 42 terminal tests')
    dim=get('dim','overlap')
    assert [r[1:4] for r in dim]==rows(Path('exterior/orders'))
    parts={r[1]:r for r in dim if r[2:4]==['3','0']}
    cases={'J10,J10,E22,E2-2,E20':Q(-32768,135),'J10,J10,E20,E20,E20':Q(0),
           'J10,J10,B21,B2-1,E20':Q(-512,15),'J10,J10,B2-1,B2-1,E22':Q(0)}
    for k,integral in cases.items():
        group=[r for r in dim if r[2]=='3' and sorted(r[1].split(','))==sorted(k.split(','))]
        assert {r[3] for r in group}=={'0','1'}
        assert all(r[4]=='4' and Q(r[5])==integral and Q(r[7])==-integral/4 for r in group)
    assert [r[8] for r in dim if r[1]=='J10,J10,B21,B2-1,E20' and r[2]=='3']==['7016/1715','76408/25725']
    assert -cases['J10,J10,E22,E2-2,E20']/8/Q(256,3)==Q(16,45)
    assert -cases['J10,J10,B21,B2-1,E20']/8/24==Q(8,45)
    print('Dimensional overlaps, fixed Kerr residues and finite transverse comparison')
    old=rows(m/'original.dat')
    exterior=get('vacuum','flux')
    readings=[r for r in get('vacuum','reading') if r[1].count(',')==3]
    assert len(exterior)==len(readings)==54 and len(old)==18
    assert len(get('vacuum','Ricci'))==54 and all(r[3]=='0' and int(r[4])>0 for r in get('vacuum','Ricci'))
    for i,r in enumerate(old):
        legs=labels[i];T,*R=map(Q,r)
        assert Q(flow[i][4])==T
        a,b,c=[int(x[2:]) for x in legs]
        key=legs[0][0]+''.join(x[1] for x in legs)
        mean={'E223':0,'E232':Q(-8*a,2835),'B223':Q(8*(a-b),2835),'E234':Q(2*(a+2*b),496125),'E243':Q(-44*(2*a+b),4465125)}[key]
        assert sum(R)==3*T*mean and a*R[0]+b*R[1]+c*R[2]==0
        for j in range(3):
            rec=readings[3*i+j]
            assert parts[rec[1]][7:9]==['0',rec[3]]
            assert Q(rec[4])==R[j]==-(Q(rec[2])+Q(rec[3]))/4
            assert -4*(R[(j+1)%3]-R[(j+2)%3])==Q(flow[i][7+j])
            assert exterior[3*i+j][1:]==['_'.join(['J10']+legs),['3/7','4/19','100/101'][j]]+flow[i][7:10]
            if j<2:assert get('local','local')[18*j+i][-3:]==flow[i][7:10]
    assert get('local','local')[-1][-1]=='8192/4725'
    print('54 subtracted readings, three radii, two local completions and matched torque')
    dy=get('dynamic')
    assert dy==rows(m/'dynamic.dat') and len(dy)==12
    assert [r[1:] for r in dy]==[r[1:] for r in get('metric','vacuum21')]
    for i,r in enumerate(dy):
        j=[1,0,6,4,15,9][i%6];v=([1,3,-4],[3,-2,-1])[i//6]
        assert r[1:4]==labels[j] and list(map(int,r[4:7]))==v and '0' not in r[-3:]
        assert flux(Q(flow[j][4]),v,Q(flow[j][5]))==list(map(Q,r[-3:]))
        rec,=[e for e in get('angular','dyn'+str(i//6+1)) if e[1:4]==r[1:4]]
        assert rec[-3:]==r[-3:]
    controls=get('controls')
    assert controls[4:-1]==get('stress') and controls[-2]==['rejected','18']
    for r in controls[4:-2]:assert all(int(x)>0 for x in r[3:])
    for r in controls[:3]:
        a,b=map(Q,r[2:4]);res=-Q(256,45)*(a-b)
        assert Q(r[4])==res
        if a+b:assert Q(r[6])==res/(Q(2,3)*(a+b))
        else:assert res==Q(-1024,45) and r[-1]=='obstructed'
    assert controls[-1][2:6]==['195','matched','torque','18']
    print('36/36 unspun components, transported charge, stationary obstruction, 18 detected faults')
    formal(d,channels)
    print('PASS offline replay')
if __name__=='__main__':verify()
