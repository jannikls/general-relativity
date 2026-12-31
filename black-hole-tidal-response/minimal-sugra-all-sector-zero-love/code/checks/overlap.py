if not __debug__:
    raise SystemExit("Disable Python optimization for these checks.")
"""Small single-process transcript consistency check using exact decimal fractions."""
import re
from fractions import Fraction as Q
from pathlib import Path
from sys import argv
def require(cond,where):
    if not cond: raise RuntimeError(where)
def parse(s):
    v,r=s.split('+/-')
    v=Q(v.strip() or '0')
    r=Q(r.strip())
    require(r>=0,s)
    return (v-r,v+r)
def intersection(intervals,context):
    left=max(v[0] for v in intervals)
    right=min(v[1] for v in intervals)
    require(left<=right,context)
    return left,right
def times(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)
def minus(a,b):
    return a[0]-b[1],a[1]-b[0]
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def data(name):
    t=Path('logs',name).read_text()
    require(t.endswith("PASS\n"),name)
    return t
def fields(line):
    return {k:parse(v) for k,v in re.findall(r'([A-Z_]+) \[([^\]]+)\]',line.upper())}
table=Path(argv[1],'TWO_CENTER_AND_DOUBLE_BUBBLE.md').read_text().replace('−','-')
printed={a+b:(Q(x),Q(y)) for a,b,x,y in re.findall(r'^\| \((\d),(\d)\) \| \[([^,]+), ([^\]]+)\] \|$',table,re.M)}
require(len(printed)==4,'intervals')
groups={k:[[],[],[]] for k in printed}
for host in ('arm','x86b'):
    for idx,postfix in enumerate(('native','fulltrial')):
        t=data(host+'.'+postfix)
        require(re.findall(r'BITS (\d+) THREADS 1',t)==['256','512']*2 and t.count('\nPASS\n')==4,host)
        require('ASan-UBSan' in t and 'Release' in t and 'runtime error:' not in t and 'ERROR:' not in t,host)
        for k,line in re.findall('^MODE (..) (.+)$',t,re.M):groups[k][idx].append(fields(line))
for name in ['arm.log','x86a.log','x86b.log']:
    t=data(name)
    require(re.findall(r'0\.9\.0 (\d+) 1$',t,re.M)==['256','512'] and t.count('\nPASS\n')==2,name)
    for a,b,line in re.findall(r'^\((\d), (\d)\) N 7 (.+)$',t,re.M):
        groups[a+b][2].append(fields(line))
for mode,(fixed,full,py) in sorted(groups.items()):
    require((len(fixed),len(full),len(py))==(8,8,6),mode)
    for key in ('FP','D','E_LO','E_GAP','K_LO','K_HI','WIDTH'):
        intersection([p[key] for p in fixed],(mode,key))
    for key in ('FP','D','K_LO','K_HI'):
        intersection([p[key] for p in full+py],(mode,key,'target and full trial'))
    for item in full+fixed:
        intersection([p['WIDTH'] for p in py]+[item['WIDTH']],(mode,'published width'))
    K=[];E=[]
    lo,hi=printed[mode]
    for p in fixed+full+py:
        kl,kr=p['K_LO'],p['K_HI']
        require(lo<kl[0]<=kl[1]<kr[0]<=kr[1]<hi and p['WIDTH'][0]>0,mode)
        intersection([p['WIDTH'],minus(kr,kl)],mode)
        K.append((kl[0],kr[1]))
        en=minus(times(K[-1],p['D']),p['FP'])
        if 'E_LO' in p:
            intersection([times(p['D'],p['WIDTH']),p['E_GAP']],mode)
            en=intersection([en,(p['E_LO'][0],plus(p['E_LO'],p['E_GAP'])[1])],mode)
        E.append(en)
    common=intersection(K,mode)
    energy=intersection(E,mode)
    require(energy[0]>0 and (common[1]<0 if mode=='21' else common[0]>0),mode)
    print(mode,'all 22 K and energy enclosures intersect. Common K',*map(str,common))
    print(mode,'common energy',*map(str,energy))
    print('Fixed-trial FP,D,E_LO,E_GAP,K_LO,K_HI,WIDTH overlap across eight runs.')
    print('Unrounded trials match reported Python endpoints at printed precision.')
print('PASS')
