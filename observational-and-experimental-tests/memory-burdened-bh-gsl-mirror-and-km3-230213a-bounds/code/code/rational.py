"""Exact finite saddle and a machine-readable grid summary. No numeric dependencies."""
if not __debug__: raise SystemExit("run without -O")
from fractions import Fraction as Q
from pathlib import Path
import csv
rows=[[Q(x) for x in line.split()] for line in Path('data/mix.txt').read_text().splitlines()]
assert len(rows)==44 and all(len(row)==33 for row in rows)
a,b=[next(row for row in rows if row[0]==m) for m in (4000,30000)]
p,q,r,t=a[5],a[26],b[5],b[26]
d=q-p+r-t
u=(r-t)/d
l=(q-t)/d
assert 0<u<1 and 0<l<1
upper=max(u*x+(1-u)*y for x,y in zip(a[5:],b[5:]))
lower=min(l*row[5]+(1-l)*row[26] for row in rows)
if lower!=upper:raise ValueError('saddle gap')
print('exact event weight at 4000 g',u)
print('exact dual weight on KG',l)
print('exact minimax ratio for recorded decimal matrix',lower,float(lower))
print('exact maximum mean under hard ceilings',1/upper,float(1/upper))
for host in ('arm64','linux_a','linux_b'):
 lines=Path('results/'+host+'.txt').read_text().splitlines()
 assert len(lines)==1223 and lines[0]=='BEGIN 256' and lines[611]=='BEGIN 512' and lines[-1]=='PASS'
 for start in (1,612):
    assert [s.split()[0] for s in lines[start:start+610] if s.startswith(('mix.primal ','mix.dual '))]==['mix.primal','mix.dual']
 for line in lines:
    if line.startswith(('mix.primal ','mix.dual ')):
       m,h=map(Q,line.split(' ',1)[1].strip('[]').split(' +/- '))
       assert abs(m-lower)<=h
print('AGREES WITH ARB')
v={r.split()[0]:r.split()[1].lstrip('[') for r in Path('results/arm64.txt').read_text().split('BEGIN 512')[0].splitlines() if r.startswith('grid')}
import io
with io.StringIO(newline='') as f:
 w=csv.writer(f)
 w.writerow(['k','baseline_nodes','M0_first_g','M0_last_g','Mq_first_g','Mq_last_g','Mq_first_dwarf_weak_M0_g','Mq_first_dwarf_strong_M0_g','Mq_first_dwarf_weak_Mq_g','Mq_first_dwarf_strong_Mq_g'])
 for j in range(7):
    def get(x):
       b=v.get('grid%d.'%j+x)
       if b is None:return ''
       return format(float(b),'.9g') if Q(b) else 'closed'
    w.writerow([j/2,int(Q(v['grid%d.count'%j])),*[get(k) for k in ('first0','last0','firstQ','lastQ')],*[get('dSphFirstQ'+str(k)) for k in range(4)]])
 assert f.getvalue().splitlines()==Path('results/window.csv').read_text().splitlines()
