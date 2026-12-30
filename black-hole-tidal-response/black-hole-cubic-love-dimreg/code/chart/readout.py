"""Postprocessor using Python fractions, independent of FLINT."""
from fractions import Fraction as F
import json
from pathlib import Path
assert __debug__
def rows(name):
    return Path(__file__).resolve().parents[1].joinpath('data',name+'.txt').read_text().splitlines()
batch=rows('grid')
standard=list(map(json.loads,batch[64:]))
rotations=list(map(json.loads,rows('rotate')))
def extract(r):
    legs=r['legs'].split(',')
    weight=sum(int(z[1]) for z in legs)
    mag=sum((F(1,int(z[1])) for z in legs if z[0]=='B'),F(0))
    N=weight+1
    assert r['N']==N and len(r['I0'])==N+6 and not F(r['I0'][N])
    h=m=F(0)
    for j,c in enumerate(map(F,r['I0'])):
        if j==N:continue
        h+=c/(N-j)
        m+=(-1 if (N-j)%2 else 1)*c/(N-j)
    p=F(r['IprimeRaw'])
    wrong=p
    for mask,i,rank,charge,v,t in r['residues']:
        pair=[z for j,z in enumerate(legs) if mask & (1<<j)]
        assert mask in (3,5,6) and rank==sum(int(z[1]) for z in pair)-i
        assert charge==sum(int(z[2:]) for z in pair)
        p-=weight*F(v)*F(t)/(weight-i)
        wrong-=F(v)*F(t)
    assert h==F(r['horizon']) and -p/weight==F(r['point']) and wrong==F(r['Iprime'])
    sym=(m-h)/8;ms=(p/weight-h)/4;fac=1+mag/weight
    assert ms==F(r['ms'])
    if not r['residues']:
        assert 2*p==(weight-mag)*h+(weight+mag)*m
    return dict(sym=str(sym),ms=str(ms),fac=str(fac),delta=str(ms-fac*sym),Fminus=str(m),
                badWeight=wrong!=p,rawDiff=r['raw']!=r['ms'])
table=[]
for i,row in enumerate(standard):
    obs=extract(row)
    table.append(obs)
    print(json.dumps(dict(id=i,**obs),sort_keys=True))
assert len(table)==27
# Independent endpoints and weighted denominator test for the separate lift.
tilt=json.loads(batch[63])
d=list(map(F,tilt['I0']))
outer=sum(c/(9-i) for i,c in enumerate(d) if i!=9)
mirror=sum(c*(-1 if i%2==0 else 1)/(9-i) for i,c in enumerate(d) if i!=9)
raw,z=F(tilt['rawPrime']),F(tilt['v2'])
sym=(mirror-outer)/8
weighted=(-outer+raw/8-z/6)/4
shift=(F(tilt['evPrime'])/8-F(tilt['ct2'])/6)/4
assert [outer,mirror,sym,weighted,shift,weighted-shift]==[F(tilt[k]) for k in ('H','Hm','sym','ms','delta','projected')]
assert raw-z==F(tilt['Iprime']) and weighted-shift==F(9,8)*sym and shift!=0
assert weighted!=(-outer+(raw-z)/8)/4
assert (weighted-shift-1152*F(-76,4725))/(-576)==F(-8,315)
def key(r):return sorted(r['legs'].split(','))
exposed=set()
for r in rotations:
    i,=[i for i,t in enumerate(standard) if key(t)==key(r)]
    obs=extract(r)
    for k in ('sym','ms','fac','delta'):assert obs[k]==table[i][k],(i,k,r['legs'])
    if r['residues']:exposed.add(i)
    print(json.dumps(dict(id=i,labels=r['legs'],poles=r['residues'],**obs),sort_keys=True))
assert len(rotations)==19
empty=[i for i,r in enumerate(standard) if not r['residues'] and r['ms']!='0']
assert len(empty)==14
print(json.dumps(dict(empty=empty,exposed=sorted(exposed),remaining=sorted(set(empty)-exposed),
                      badWeight=[i for i,t in enumerate(table) if t['badWeight']],
                      rawDiff=[i for i,t in enumerate(table) if t['rawDiff']])))
