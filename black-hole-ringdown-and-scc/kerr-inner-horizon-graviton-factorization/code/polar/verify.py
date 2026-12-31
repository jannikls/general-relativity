"""Check sealed run structure, interval comparisons, budgets and mutation failures."""
from pathlib import Path
from flint import arb as B,ctx
from hashlib import sha256
from collections import Counter
import re
assert __debug__
ctx.prec=512
hosts=['arm64','x86a','x86b']
budgets={
 500:(21,'1.94884','.005704','.002960','1.94017','1.84218','1.94'),
 900:(8,'.366996','.00002269','8.77e-10','.366973','.365463','2.90e-7'),
 956:(7,'.328072','.000004945','5.34e-12','.328067','.319767','5.34e-12'),
 990:(5,'.310186','.000002121','1.453e-9','.310183','.269010','3.21e-15')}
bands={tuple(map(int,s.split())) for s in Path('data/bands.txt').read_text().splitlines()}
assert len(bands)==len(Path('data/bands.txt').read_text().splitlines())==37
assert sha256(Path('data/bands.txt').read_bytes()).hexdigest()=='08455ca2cba4a78d2b440dca2f0d95335b12d4d6a1726e8c3a57f67be0d19c45'
for sp,l,u,v,P,N in bands:
    a=B(sp)/1000
    d=(1-a*a).sqrt()
    assert a/(1+d)<B(u)/1000<a/(1-d)<B(v)/1000<(a+8*d)/(1-d)
wanted={tuple(map(int,line.split())) for line in Path('data/modes.txt').read_text().splitlines()}
assert len(wanted)==57
assert sum(row[4] for row in bands)==1277
assert sum(row[4]*row[5] for row in bands)==44233
infinite={500:'5.12e-8',900:'3.78e-39',956:'1.36e-48',990:'2.67e-63'}
def balls(line):
    return [B(x) for x in re.findall(r'\[[^\]]+\]',line)]
def block(job,host,cfg,bits):
    txt=Path(f'logs/{job}-{host}.log').read_text()
    assert not re.search(r'ERROR:|runtime error|SUMMARY:|MUTANT_ACCEPTED|AddressSanitizer:|cpp:[0-9]+:|hpp:[0-9]+:',txt)
    tag=f'{job} {cfg} {bits}'
    assert txt.count('BEGIN '+tag)==txt.count('PASS '+tag)==1 and txt.count('PASS ')==4
    return txt.split('BEGIN '+tag+'\n')[1].split('PASS '+tag+'\n')[0].splitlines()
def rows(block,name):
    return [l for l in block if l.startswith(name+' ')]
def one(block,name):
    a=rows(block,name)
    assert len(a)==1,(name,len(a))
    return a[0]
baseline={}
def compare(key,x):
    if key in baseline:
        assert baseline[key].overlaps(x),(key,baseline[key],x)
        baseline[key]=baseline[key].intersection(x)
    else:baseline[key]=x

for host in hosts:
 for cfg in ['rel','san']:
  for bits in [256,512]:
    low,tail,modes,pv=[block(j,host,cfg,bits) for j in ('low','tail','modes','pv')]
    print(host,cfg,bits,end=' ')
    assert len(rows(pv,'GRONWALL'))==2
    for line,cap,dev in zip(rows(pv,'GRONWALL'),[741,3359],['.530','.348']):
        integral,deviation=balls(line)
        assert 0<integral<cap and 0<deviation<B(dev)
    assert len(rows(low,'LOW'))==37
    conservative=Counter()
    seen=set()
    sums=Counter()
    for line in rows(low,'LOW'):
        spec=tuple(map(int,line.split()[2:8]))
        assert spec in bands and spec not in seen and int(line.split()[1])==bits
        seen.add(spec)
        a,b,c=balls(line)
        compare(('low',spec),a)
        assert b>0 and b<B('1e-10') and (a-b).overlaps(c)
        sums[spec[0]]+=c
        conservative[spec[0]]+=a.lower()-b.upper()
    for s,(L,*f) in budgets.items():
        assert sorted(x[1] for x in seen if x[0]==s)==list(range(2,L+1))
        lo,o,t,floor,asked,raw=map(B,f)
        out,tailcap,charge=balls(one(tail,f'DEBIT {s} {L}'))
        compare(('charge',s),charge)
        assert (out+tailcap).overlaps(charge) and charge>0
        assert conservative[s]>lo and conservative[s]-out-tailcap>floor
        assert sums[s]>lo and out<o and tailcap<t and lo-o-t>floor and floor>asked
        assert 0<balls(one(tail,f'RAW {s} 8'))[0]<raw
        assert 0<balls(one(tail,f'INFINITE {s}'))[0]<B(infinite[s])
        assert out>0 and tailcap>0
        print(s,(sums[s]-charge).str(10),end=' ')
    assert len(rows(tail,'INFINITE'))==len(rows(tail,'DEBIT'))==4
    assert len(rows(tail,'OUT'))==37
    for s,(L,*_) in budgets.items():
        comp=sum(balls(one(tail,f'OUT {s} {l}'))[0] for l in range(2,L+1))
        O,T,_=balls(one(tail,f'DEBIT {s} {L}'))
        assert O.overlaps(comp)
        if L+1 in [8,9,22]: assert T.overlaps(balls(one(tail,f'RAW {s} {L+1}'))[0])
    seen=set();counts=Counter();worst=B(0)
    for line in rows(modes,'MODE'):
        key=tuple(map(int,line.split()[1:6]))
        assert key not in seen
        seen.add(key)
        s,spin,l,m,w=key
        sector=line.split()[6];counts[sector]+=1
        a=B(s)/1000;d=(1-a*a).sqrt();q=B(w)/1000-m*a/(2*(1+d));p=B(w)/1000-m*a/(2*(1-d))
        assert sector==('S' if q<0 else 'M' if p<0 else 'P')
        G,n,cov,prod,err=balls(line)
        assert G*q>0 and n>0 and cov.overlaps(prod) and 0<=err<B('1.128571e-48')<B('1.13e-48')
        ny=1/(4*B.pi()*abs(p)*(1-d)/d).expm1()
        model=abs(p)*abs(G)*((1+n+ny) if q<0 else (n-ny))
        assert not p.contains(0) and not q.contains(0) and model.overlaps(prod) and model.overlaps(cov)
        if bits==512:assert err<B('1.392394e-55')
        if err>worst:worst=err
        if sector=='S':assert cov>0
        if key==(500,2,4,2,850): assert cov<0 and cov.overlaps(B('[-7.15783e-6 +/- 5e-12]'))
        compare(('cov',key),cov)
    assert Counter(k[1] for k in seen)==Counter({2:33,1:12,0:12})
    assert counts==Counter(S=22,M=18,P=17)
    assert seen==wanted
    assert len(seen)==57 and sum(k[1]==2 for k in seen)==33
    assert {one(modes,f'REJECT {i}') for i in range(5)}=={f'REJECT {i} 57' for i in range(5)}
    print('sectors',dict(counts),'max_error',worst.str(12))
    for sp,lo,hi in [(900,'-1.10810','-1.10765'),(990,'-.17902','-.17213')]:
        width,reference,corr,result=balls(one(pv,f'PV {bits} {sp}'))
        assert width.overlaps(B('.6' if sp==900 else '.15')) and width.rad()<B('1e-8')
        assert result.contains(reference-corr) and result.contains(reference+corr)
        assert 0<corr<B('.000220168' if sp==900 else '.003439984')
        assert reference-corr>B(lo) and reference+corr<B(hi) and result<0
        compare(('pv',sp),reference)
