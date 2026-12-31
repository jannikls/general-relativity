from fractions import Fraction as Q
import hashlib, re
from pathlib import Path
base=Path(__file__).resolve().parents[1]
if not __debug__:
    raise SystemExit("Verification requires Python assertions enabled")
tables=[]
for h in ('runA','runB','runC'):
    for p in (256,512):
        lines=(base/'evidence'/f'gap-{h}-{p}.tsv').read_text().splitlines()
        assert lines[0].startswith(f'# bits={p} ') and lines[-1]=='# PASS'
        assert lines[0].endswith(' threads=1') and len(lines)==9
        data={}
        for line in lines[1:-1]:
            name,num,err=re.fullmatch(r'(\w+)\t\[([^ ]+) \+/- ([^ ]+)\]',line).groups()
            assert name not in data
            assert 0<Q(err)<Q(1,10**43)
            data[name]=(Q(num)-Q(err),Q(num)+Q(err))
        assert len(data)==7
        tables.append(data)
assert set(tables[0])=={'X0_B1000','X1_B2','X100_B400','X900_B1400','X1000_B1200','X0_B900','X2500_B3500'}
# Check common bracket endpoints using the spin-sum enclosure.
record=(base/'evidence/runC-512.tsv').read_text()
m,r=map(Q,re.search(r'^S\t\[([^ ]+) \+/- ([^ ]+)\]$',record,re.M).groups())
def feasible(q,x,b,S):
    Y=q*q
    delta=9-5*x*Y**5
    return (delta>=0 and (delta/9)**4>=(1-4*Y**4*b/9)**5
            and S*delta**4>=(4*Y**4*(b-Q(1,2))-9)**5)
for name in tables[0]:
    lo=max(tab[name][0] for tab in tables)
    hi=min(tab[name][1] for tab in tables)
    assert 1<lo<=hi
    x,b=(Q(int(k),1600) for k in re.fullmatch(r'X(\d+)_B(\d+)',name).groups())
    assert feasible(lo,x,b,m-r) and not feasible(hi,x,b,m+r)
    print(name,'nonempty common enclosure',lo,hi)
# Independent rational check of the continuum outputs, including both
# printed precision blocks. rho0 is a cap fraction, not the raw density v.
e=Q(1,65536)
a,b,c=Q(1,120),Q(1,4480),Q(1,80640)
T=a*(1-e**2)*Q(3,8)-b*(1-e**4)*Q(7,48)
d=(1-e**8)/2027520
ratio=1-c*Q(31,160)/(a*Q(7,24))
den=1600*((1+ratio)*T-d*Q(31,160))
assert den>0 and ratio>0
L=sum(Q(32,(2*j+1)*3**(2*j+1)) for j in range(140))
err=Q(36,281*3**281)
def values(log):
    u=log/den
    v=ratio*u
    X=310*u
    B=375*(u+v)
    assert 0<u<9 and 0<v<2 and 0<X<B and B>800
    assert 1600*(u+v)*T==log+d*X and 1600*(u-v)*a*Q(7,24)==c*X
    return dict(rho0=v/2,rho4=u/9,X=X,B=B,alpha3=4*X)
low,high=values(L),values(L+err)
for h in ('runA','runB','runC'):
    lines=(base/'evidence'/f'band-{h}.tsv').read_text().splitlines()
    assert len(lines)==14
    for i,p in [(0,256),(7,512)]:
        assert re.fullmatch(rf'# bits={p} flint=\S+ threads=1',lines[i]) and lines[i+6]=='# PASS'
        seen=set()
        for row in lines[i+1:i+6]:
            key,num,rad=re.fullmatch(r'(\w+)\t\[([^ ]+) \+/- ([^ ]+)\]',row).groups()
            assert key in low and key not in seen and 0<Q(rad)<Q(1,10**43)
            seen.add(key)
            l,r=Q(num)-Q(rad),Q(num)+Q(rad)
            assert l>0
            if key=='alpha3':
                l,r=l*l,r*r
            assert l<=low[key]<=high[key]<=r
        assert seen==low.keys()
src=(base/'src/Escape.lean').read_text()
log=(base/'evidence/extra.log').read_text()
names=re.findall('^theorem (\\w+)',src,re.M)
assert len(names)==11 and hashlib.sha256(src.encode()).hexdigest() in log
assert 'replaying Escape' in log and 'PASS 11' in log
for n in names: assert f"'Escape.{n}' depends on axioms: [propext, Classical.choice, Quot.sound]" in log
print('PASS 7 thresholds in six runs and 11 supplemental axiom lists')
