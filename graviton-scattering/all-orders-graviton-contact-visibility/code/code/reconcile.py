"""Cross-check every saved sector, exact determinant, mutation target and Arb enclosure."""

def require(ok, detail="certificate check failed"):
    if not ok:
        raise ValueError(detail)

from collections import Counter
import sys,math,re
from decimal import Decimal
from pathlib import Path
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
P=Path('logs')
primes=[1000003,1000033,1000037]
require(all(all(p%i for i in range(2,math.isqrt(p)+1)) for p in primes))
dim={}
for line in (P/'dimensions.txt').read_text().splitlines():
    m,h,d,n=map(int,line.split())
    require((m,h,d) not in dim and n>=0)
    dim[m,h,d]=n
expected={(m,h,d) for m,last in zip(range(4,9),(8,6,4,6,4))
          for h in range((m+1)//2,m+1) for d in range(0,last+1,2)}
require(dim.keys()==expected)
want={k:n for k,n in dim.items() if n}
for host,p in zip(('A','B'),primes):
    ranks={}
    key=None
    for l in (P/(host+'.pivots')).read_text().splitlines():
        w=l.split()
        if w[0]=='class':
            require(key is None and len(w)==7)
            key=tuple(map(int,w[1:4]));require(int(w[5])==p)
            require(key not in ranks and want[key]==int(w[4]))
            pivots=set()
        elif w[0]=='pivot':
            require(int(w[1]) not in pivots and 0<int(w[2])<p)
            require(key is not None and 0<=int(w[1])<want[key]+2 and w[3]==':')
            m,h,d=key
            require(len(w)==4+2*m+d)
            charges=[0]*m
            for edge in map(int,w[4:]):
                i,j=divmod(edge%64,8)
                require(0<=edge<128 and i<j<m)
                sign=1 if edge<64 else -1
                charges[i]+=sign
                charges[j]+=sign
            require(charges==[4]*h+[-4]*(m-h))
            pivots.add(int(w[1]))
        else:
            require(key is not None and len(w)==4 and w[2]=='attempts')
            require(w[0]=='rank' and len(pivots)==int(w[1]))
            ranks[key]=int(w[1])
            key=None
    require(key is None and ranks==want)
    exact={};blind={}
    lines=(P/(host+'.det')).read_text().splitlines()
    require(lines and lines[-1]=='ALL EXACT')
    lines.pop()
    for l in lines:
        w=l.split()
        require(len(w)==11 and w[0] in ('base','FC6') and w[5]=='det_mod' and w[9]=='det_Z')
        key=tuple(map(int,w[1:4]))
        v=int(w[10])
        family=blind if w[0]=='FC6' else exact
        require(key not in family)
        require(v and all(v%q==int(z)!=0 for q,z in zip(primes,w[6:9])))
        family[key]=int(w[4])
    require(exact==want and blind=={k:n for k,n in want.items() if k[0]==6 and not k[2]})
    print(host,len(ranks),'nonempty sectors;',len(exact)+len(blind),'nonzero integer determinants, each nonzero mod',*primes)
cnt=Counter()
for (m,h,d),n in dim.items():cnt[m,2*m+d]+=n*(1+(2*h!=m))
require(cnt[5,14]==22 and cnt[6,12]==7)
print('m weight dim = visible (including parity mates)')
for (m,w),n in sorted(cnt.items()):print(m,w,n)
print('FC6 top d=18',cnt[6,12])
print(len(dim),'sectors before reflection;',len(dim)-len(want),'empty;',sum(cnt.values()),'base dimensions with reflection')
for host in ('A','B','C'):
    data=(P/(host+'.arb')).read_text()
    blocks=re.split(r'^precision (\d+) bits.*$',data,flags=re.M)
    require(blocks[1::2]==['256','512'])
    vals=[]
    for block in blocks[2::2]:
        match=re.findall(r'^limit_F \[(\S+) \+/- (\S+)\]$',block,re.M)
        require(len(match)==1)
        vals.extend(match)
    from decimal import getcontext
    getcontext().prec=170
    balls=[(Decimal(v),Decimal(e)) for v,e in vals]
    center=Decimal('1.1238797375965077279694193634581252265046591819716242855639064005')
    for (v,e),tol in zip(balls,('1e-64','1e-139')):
        require(v.is_finite() and e.is_finite() and 0<=e<Decimal(tol))
        require(abs(v-center)+e<Decimal('1e-64'))
    require(abs(balls[0][0]-balls[1][0])<=balls[0][1]+balls[1][1])
    print(host, 'two enclosures within 1e-64 of common decimal')
axioms=(P/'axioms.log').read_text().splitlines()
require(not any('sorry' in s or 'warning' in s or 'error' in s for s in axioms))
for s in axioms[1:-1]:
    if 'does not depend on any axioms' in s:continue
    require(set(s.split('[')[1].split(']')[0].split(', '))<={'Classical.choice','Quot.sound','propext'})
names=re.findall('^theorem (\\w+)',Path('lean/Audit.lean').read_text(),re.M)
require(len(names)==len(set(names))==143 and axioms[-1]=='143 theorem checks complete')
require([s.split("'")[1] for s in axioms[1:-1]]==['Audit.'+n for n in names])
rej=[s.split('exit=1 ')[1] for s in (P/'mutations.log').read_text().splitlines() if s.startswith('REJECT ')]
require(len(rej)==len(set(rej))==44)
require(rej==Path('lean/changes.tsv').read_text().splitlines())
print(len(names),'Lean declarations checked;',len(rej),'targeted failures')

