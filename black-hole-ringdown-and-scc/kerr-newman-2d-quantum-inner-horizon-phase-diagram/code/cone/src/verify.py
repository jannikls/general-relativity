"""Run in a flat scratch copy of the source, Lean files and evidence logs."""
from pathlib import Path
import hashlib,re
from decimal import Decimal as D
from xml.etree import ElementTree as ET

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

def read(n):return Path(n).read_text()
ET.parse('latitude.svg')
for name in ['arm','x86b','x86c']:
    log=read(name+'.log')
    for f in ['iwp.py','cones.py']:
        require(hashlib.sha256(Path(f).read_bytes()).hexdigest() in log)
    for what in ['IWP','cones']:
        for bits in (256,512):require(log.count(f'PASS {what} {bits}')==1)
    br=[x for x in log.splitlines() if x.startswith('BRACKET')]
    require(len(br)==32 and br[:16]==br[16:])
    if name=='arm':ref=br
    else:require(ref==br)
    err=[D(v) for v in re.findall(r'difference \[\+/- ([0-9.e+-]+)\]j',log)]
    require(len(err)==6 and max(err)<D('1e-70'))
    print(name,'brackets replicated, IWP displayed difference radii',max(err[:3]),max(err[3:]))
expected={'avg','pole','equator','neutrino'}
require({line.split()[1] for line in ref[:16] if ' lambda ' in line} >= expected)
for line in ref[:16]:
    if ' lambda ' in line and (line.split()[1] in ['avg','pole','equator','neutrino']):
        name,_,lo,hi=line.split()[1:5]
        require(int(hi)==int(lo)+1)
        body=read('Bounds.lean').split('theorem '+name+'_lambda55 ',1)[1].split(':=',1)[0]
        require(f'{lo}/10^55 < slope y ∧ slope y < {hi}/10^55' in body)
        print(line)
sources=['A','B','Matching','Roots','Bounds']
logs='\n'.join(read('lean-'+n+'.log') for n in ['AB']+sources[2:])
require('error' not in logs and 'sorry' not in logs)
theorems=[]
for file in sources:
    src=read(file+'.lean')
    require(not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',src))
    names=re.findall(r'^theorem (\w+)',src,re.M)
    theorems.extend(names)
    print(file,len(names))
    for n in names:
        ax=re.findall(r"'(?:KNCone|Audit)\."+n+r"' depends on axioms: \[(.*)\]",logs)
        require(len(ax)==1 and set(ax[0].split(', '))<={'propext','Classical.choice','Quot.sound'},(n,ax))
require(len(theorems)==len(set(theorems))==135)
require('44 accepted controls and 44 target-local rejections' in read('mutation-audit.log'))
f={}
for line in read('finite.log').splitlines():
    row=line.split()
    f[tuple(row[:5])]=[D(z) for z in row[7:] if z!='axis-zero' and '=' not in z]
require(len(f)==18)
count=0;worst=D(0)
for line in read('projected.log').splitlines():
    row=line.split()
    u=f[tuple(row[:4]+['2'])]
    require(len(row)==10 and len(u)==3)
    require(all(v.is_finite() for v in u))
    for x,y in zip(u,row[-3:]):
        require(D(y).is_finite())
        worst=max(worst,abs(x-D(y)));count+=1
require(count==33 and worst<D('6e-13'))
print('projected comparisons',count,'max printed discrepancy',worst)
axis={}
for line in (read('axis.log')+read('axis-edges.log')).splitlines():
    q=D(line.split()[0].split('=')[1])
    if 'lmax=8' in line or q not in axis:axis[q]=D(line.split('C=')[-1])
totals=[]
for line in read('rn-edges.log').splitlines():
    if line.startswith('Q '):q=D(line.split()[1])
    if line.startswith('8 '):
        v=D(line.split('cum=')[1].split()[0])
        print('Q',q,'C_em',axis[q],'C_nu',v,'sum',axis[q]+v)
        totals.append(axis[q]+v)
require([v>0 for v in totals]==[False,True,True,False])
print('PASS verification')
