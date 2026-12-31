"""Read the second set of calculations with exact decimal interval endpoints."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import re, hashlib, sys
if not __debug__: raise SystemExit("Enable Python assertions")
def load(key):
    return Path('records',key+'.txt').read_text()
def balls(s):
    out=[]
    for z in re.findall(r'\[([^\]]+)\]',s):
        v,_,r=z.partition(' +/- ')
        m,t=Q(v),Q(r or '0')
        assert t>=0
        out.append((m-t,m+t))
    return out
def lines(txt,start):
    return [s for s in txt.splitlines() if s.startswith(start)]
def replay(txt):
    assert re.findall('^END (.+)$',txt,re.M)==[k+' '+b for k in ('closure','patch','tube') for b in ('256','512')]
    rows=lines(txt,'ROW ')
    assert [(int(x.split()[1]),int(x.split()[2])) for x in rows]==[(p,i) for p in (256,512) for i in range(3740,4280,20)]
    for x in rows:
        a=int(x.split()[2])
        limits=(143,334,477,763) if a<4000 else (267,628,895,1429)
        for (u,v),limit in zip(balls(x),limits,strict=True):
            assert 0<u<=v<Q(limit,1000)
    windows=lines(txt,'rank0 ')
    assert [x.split()[1] for x in windows]==['j=1','j=2','j=4']*2
    for x,(a,b) in zip(windows,[(933,3195),(34282,45685),(608454,1734350)]*2):
        zero,half,left,right,tail=balls(x)
        assert Q(a,10**8)<left[0]<right[1]<Q(b,10**8)
        for p,q in (zero,half): assert left[0]<=p<=q<=right[1]
    assert len(lines(txt,'gap '))==6 and min(balls(x)[0][0] for x in lines(txt,'gap '))>Q('3.81')
    assert len(lines(txt,'external '))==6 and max(balls(x)[0][1] for x in lines(txt,'external '))<Q('2.70e-13')
    assert len(re.findall(r'^skipped \d+ misses 0$',txt,re.M))==6
    for tag,budgets in [('face ',[-500,-700]),('tube ',[2400,-700,-250])]:
        entries=lines(txt,tag)
        assert [int(r.split()[1]) for r in entries]==list(range(len(budgets)))*6
        for r in entries: assert balls(r)[0][1]<Q(budgets[int(r.split()[1])],1000)
    for tag,cap in [('shell charge ','1.183e-16'),('matching error ','3.641e-11')]:
        assert len(lines(txt,tag))==6 and max(balls(r)[0][1] for r in lines(txt,tag))<Q(cap)
def gains(s):
    for tag,n,panel,source in [('gain',66,191,'sector'),('credit',126,2,'credit')]:
        angular=[list(map(int,l.split()[3:])) for l in lines(load('tables'),'angle '+source+' ')]
        assert len(angular)==192
        for b in (256,512):
            assert re.search(fr'^BEGIN {tag} {b} {n} FLINT \S+ FAILED_ROWS 0 [0-9a-f]{{64}}$',s,re.M)
            for i,r in enumerate(lines(s,f'panel {tag} {b} ')):
                assert r.split()[3:5]==[str(i),str(panel)] and i<8
                assert int(Q(r.split()[5])*10**6)==min(a[i] for a in angular)==angular[panel][i]
            assert len(lines(s,f'panel {tag} {b} '))==8
def levels(s):
    assert 'bits 320' in s
    bounds={1:(-337934,-337930),2:(-814921,-814917),4:(195353728,195353732)}
    assert len(lines(s,'aggregate '))==3
    for r in lines(s,'aggregate '):
        l,h=bounds.pop(int(r.split()[1][2:]))
        x,y=balls(r)[-1]
        assert l<x*10**9-Q('1.6') and y*10**9+Q('1.6')<h
    assert not bounds
def batches():
    stats=Counter()
    changed=0
    total=Q(0)
    for line in load('batches').splitlines():
        v=line.split()
        assert len(v)==18 and v[1:3]==['BEGIN','ref'] and re.fullmatch('[a-f0-9]{64}',v[7])
        stats[v[0],int(v[3])]+=int(v[4])
        if v[0] not in ('group','extra'): assert int(v[10])==0 and Q(v[15])==0
        changed+=int(v[10])
        total+=Q(v[15])
    assert stats=={('core',256):454,('fix',256):228,('direct',256):2857,('direct',512):70,
                   ('vertical',256):192,('vertical',512):192,('group',256):870,('extra',256):740,('extra',512):246}
    assert changed==234 and 0<total<Q('4.907e-14') and 2*total<Q('1e-13')
def diagnostic():
    s=load('scattering')
    entries=lines(s,'J ')
    assert Counter(int(x.split()[1]) for x in entries)=={1:10,2:10,4:10}
    for r in entries:
        x,y,e=balls(r.split(' Nref ')[1])[:3]
        assert max(x[0],y[0])<=min(x[1],y[1]) and e[1]<Q('1.312e-22')
    assert Q(lines(s,'two spin weights, Jacobi diagonalizations 60 ')[0].split()[-1])<Q('2.28e-13')
    ext=lines(s,'j ')
    assert len(ext)==9 and max(Q(r.split()[-1]) for r in ext)<Q('2.43e-23') and 'EXTERIOR PASS' in s
    s=load('channels')
    assert len(lines(s,'norm '))==12 and len(lines(s,'POINT '))==60 and 'CHANNELS PASS' in s
    for r in lines(s,'norm '):
        assert len(balls(r))==2 and all(u<=1<=v for u,v in balls(r))
    assert max(map(Q,lines(s,'60 points, 120 signed squares')[0].split()[-2:]))<Q('2.86e-12')
    s=load('reduced')
    assert 'REDUCED PASS' in s and len(lines(s,'two-current '))==9
    for r in lines(s,'two-current '):
        assert Q(r.split('R drift ')[1].split()[0])<Q('1.57e-25') and Q(r.split()[-1])<Q('9e-19')
    assert 'moment 91015740601081815040 ' in s
def formal():
    for line in Path('records/formal.sha256').read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest
    s=load('formal')
    assert 'version 4.37.1,' in s and len(lines(s,'BUILD '))==19
    rows=re.findall(r"'((?:Bridge|SmallSpin)\.\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",s)
    for name,deps in rows:assert set(filter(bool,deps.split(', ')))<={'propext','Quot.sound','Classical.choice'}
    assert Counter(k.split('.')[0] for k in dict(rows))=={'Bridge':24,'SmallSpin':19}
    assert len(re.findall(r'^REJECTED \d+ (?:Bridge|SmallSpin) ',s,re.M))==18 and len(re.findall('rc 1 Break',s))==17
if __name__=='__main__':
    if len(sys.argv)==3:
        {'core':replay,'levels':levels,'gain':gains}[sys.argv[1]](Path(sys.argv[2]).read_text())
    else:
        for host in 'ABC':replay(load('replay-'+host))
        gains(load('replay-A'))
        levels(load('levels'))
        batches()
        diagnostic()
        formal()
    print('Independent records PASS')
