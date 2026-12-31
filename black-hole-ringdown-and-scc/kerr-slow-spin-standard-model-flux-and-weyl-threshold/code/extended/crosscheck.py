"""Check the radial enclosures and the independent angular sums against the earlier runs."""
from pathlib import Path
from flint import arb, ctx
import re
ctx.prec=512
def require(test, name):
    if not test: raise ArithmeticError(name)
def values(name):
    result={}
    for l in Path(name).read_text().splitlines():
        if l.startswith(('L ','J ')):
            t,s,k,v=l.split(maxsplit=3)
            key=t,int(s),int(k)
            require(key not in result,key)
            result[key]=arb(v)
    return result
old=Path('extended/arm-osc.log').read_text().split('profile 0')[0]
fresh=values('extended/expanded512-osc.log')
test={ (t,int(j),int(k)):arb(v) for t,j,k,v in (l.split(maxsplit=3) for l in old.splitlines() if l.startswith(('L ','J ')))}
require(len(fresh)==1647 and fresh.keys()==test.keys(),'extended grid')
for k,x in fresh.items():require(x.overlaps(test[k]),k)
print('extended overlap',len(fresh))
entries={}
for line in Path('data/rows.txt').read_text().splitlines():
    c,l,h,g,p,w,_,_=map(int,line.split())
    if l in ([0,100,520] if c else [0,100,200,350,1000,1600,3500]):
        for j,y in [(4,g),(2,p),(1,w)]: entries[j,c,l,h]=y
for line in Path('evidence/components.log').read_text().splitlines():
    if not line.startswith('j='):continue
    match=re.fullmatch(r'j=(\d+) chart=(\d+) l=(\d+) h=(\d+) target=(-?\d+) net (.*)',line)
    j,c,l,h,m=map(int,match.groups()[:5])
    require(entries.pop((j,c,l,h))==m and arb(match[6])*1000000>m,line)
require(not entries,'incomplete row set')
print('30 alternate lower sums checked')
text=Path('evidence/contours.log').read_text()
require(text.count('extra PASS')==4 and text.count('FAILED Fermi maximum')==2,'build checks')
for i,v in enumerate([50,210,100,310]):
    a=re.findall(f'complex box {i} log upper (.*)',text)
    require(len(a)==3 and arb(a[-1])<v,'extended ray bounds')
    require(text.count(f'ellipse {i} strips 2048 verified')==3,'strips')
for i,v in enumerate(['-0.0268','-0.1444','-0.0440']):
    a=re.findall(f'face {i} maximum excess (.*)',text)
    require(len(a)==2 and all(arb(x)<arb(v) for x in a),'polygon')
print('real and complex comparisons checked')
