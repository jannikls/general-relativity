"""Generate ceilings and angular plot data directly from the outward endpoints."""
if not __debug__:raise SystemExit('assertions needed')
import sys,re
from pathlib import Path
from fractions import Fraction as Q
sys.path.insert(0,'src')
from assemble import read,values,val
for a in range(3740,4280,20):
 rows=[[val(z) for z in re.findall(r'\[[^]]+\]',line)] for f in Path('logs').glob('closure-*.log') for line in f.read_text().splitlines() if line.startswith('ROW ') and int(line.split()[2])==a]
 assert len(rows)==6
 print('cell',a,*[-((-max(c)*10**9)//1) for c in zip(*rows)])
for name,task,index in [('sector','gain',191),('credit','credit',2)]:
 for p in (256,512):
  panels=[[Q(0)]*192 for _ in range(8)]
  for row,(v,) in read(name,p,task):
   t=values(v,-1)[5:]
   for j in range(8):
    for k in range(192):panels[j][k]+=t[j*193+1+k]
  assert all(r.index(min(r))==index for r in panels)
  if p==512:
   for k in range(192):print('angle',name,k,*[int(r[k]*10**6) for r in panels])
