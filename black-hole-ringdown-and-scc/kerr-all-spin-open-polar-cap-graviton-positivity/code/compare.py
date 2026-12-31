"""Find numerical deviations, including differences hidden by rounding in the summaries."""
from fractions import Fraction as Q
from pathlib import Path
import sys
def price(f):
 t=[s.split() for s in f.read_text().splitlines()]
 if list(map(lambda r:int(r[0]),t))!=list(range(len(t))):raise ValueError(f)
 return [Q(r[1]) for r in t]
for p in (256,512):
 for t in ('gain','x','d'):
  name=t+str(p)+'.txt'
  a=price(Path('original',name));b=price(Path('data',name))
  if len(a)!=len(b): raise ValueError(name)
  margins=[abs(x-y) for x,y in zip(a,b)];big=max(margins)
  print(name,'pairs',len(a),'changed',sum(d>0 for d in margins),'max |diff|',big,'at',margins.index(big),'sentinel changes',sum((x<=-9)!=(y<=-9) for x,y in zip(a,b)))
  if big>Q('1e-8'):raise ValueError('check impact')
