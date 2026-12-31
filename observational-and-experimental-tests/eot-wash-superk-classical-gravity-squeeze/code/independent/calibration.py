"""Independent binomial inversion and grid checks."""
from pathlib import Path
import math,csv,hashlib,re
from scipy.special import bdtr
from scipy.optimize import brentq
from functools import lru_cache
T=Path('.')
L=Path('logs')
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
print('Recomputed toys',sha(L/'toys.csv'))
assert sha(L/'toys.csv')==sha(T/'results/toys.csv')
def read(p):return list(csv.DictReader(open(p)))
rows=read(L/'toys.csv')
def grid(rows):
 acc={}
 for x in rows:
  k,aux,r=x['kernel'],x['aux'],int(x['R_um'])
  n,h,j,t,c=[int(x[f]) for f in ['n_each','kNewton','kR','slow','calls']]
  assert n==64000 and c==4*n and 0<=t<h<=n and 0<j<n
  for a,b in [('CLs',j/h),('pR',j/n),('pNewton',h/n)]:
   assert math.isclose(float(x[a]),b,rel_tol=1e-9)
  acc.setdefault((k,aux),[]).append(r)
 assert acc=={('G','gap'):[37],**{(k,mode):[20,22,24,26,28,*range(30,43-2*i)] for i,k in enumerate('GEY') for mode in ('all','normalized')}}
grid(rows)
print('totals',len(rows),sum(2*int(z['n_each']) for z in rows),sum(int(z['calls']) for z in rows),sum(int(z['slow']) for z in rows))
@lru_cache(maxsize=None)
def exact(k,n,alpha=.025):
 def inv(j,p):return brentq(lambda x:bdtr(j,n,x)-p,0,1,xtol=1e-14)
 return inv(k-1,1-alpha/2),inv(k,alpha/2)
def ratio(j,h,n,alpha=.025):
 a,b=exact(j,n,alpha); c,d=exact(h,n,alpha)
 return a/d,b/c
def crossing(x,y):
 i=next(i for i,v in enumerate(y) if v<.05)
 assert i>0 and all(v<.05 for v in y[i:])
 return x[i-1]+(x[i]-x[i-1])*(y[i-1]-.05)/(y[i-1]-y[i])
results={}
for x,cal in zip(rows,read(T/'results/calibration.csv'),strict=True):
 k,m,r=x['kernel'],x['aux'],int(x['R_um'])
 assert [k,m,str(r)]==list(cal.values())[:3]
 n,h,j,t=[int(x[f]) for f in ['n_each','kNewton','kR','slow']]
 a,b=ratio(j,h,n)
 values=[j/n,*exact(j,n),j/h,a,b,max(j-t,0)/(h+t),(j+t)/(h-t)]
 assert max(abs(u-float(v)) for u,v in zip(values,list(cal.values())[3:]))<1e-9
 results.setdefault((k,m),[]).append((r,j/n,j/h))
 if k=='G' and r in [37,39,40]:print(k,m,r,'hits R,0',j,h,'p,CLs',j/n,j/h,'CP',a,b,'slow extremes',*values[-2:])
print('All 97 interval and slow-exit rows confirmed from binomial CDF')
for (k,m),z in results.items():
 if m=='gap':continue
 r,p,y=zip(*z)
 print(k,m,'signal-only and CLs crossings',crossing(r,p),crossing(r,y))
 if k=='G':
  lo,hi=y[r.index(39)],y[r.index(40)]
  print('log-linear CLs interpolation',39+math.log(lo/.05)/math.log(lo/hi))
assert sum(int(z['calls']) for z in rows)==24832000
for f in ['independent-toys','fine']:
 data=[x.split() for x in (L/(f+'.txt')).read_text().splitlines() if x.startswith('test ')]
 assert len(data)==4
 rr=[];yy=[]
 for a in data:
  r=float(a[1]);n,h,j,t=map(int,[a[3],a[5],a[7],a[11]])
  assert t/n<1e-3
  print(f,r,'CLs',j/h,'CP joint95 pointwise',*ratio(j,h,n),'CP four-point Bonferroni',*ratio(j,h,n,.00625),'slow extremes',(j-t)/(h+t),(j+t)/(h-t))
  rr.append(r);yy.append(j/h)
 if min(yy)<.05<max(yy):print(f,'crossing',crossing(rr,yy))
def test_at(file,x):
 row=next(row.split() for row in (L/file).read_text().splitlines() if row.startswith('test '+str(x)+' '))
 return [int(row[i]) for i in [5,7,3,11]]
h,j,n,t=[sum(q) for q in zip(test_at('independent-toys.txt',39.4),test_at('fine.txt',39.4))]
print('pooled 39.4 normalized h j n t, CLs and interval',h,j,n,t,j/h,ratio(j,h,n))
for x in [37,39,40]:
 a,b,n,t=test_at('independent-toys.txt',x)
 ref=next(r for r in rows if r['kernel']=='G' and r['aux']=='normalized' and r['R_um']==str(x))
 z1,z2=int(ref['kR']),int(ref['kNewton'])
 sd=math.sqrt(1/z1+1/z2+1/a+1/b-2/n-2/64000)
 print(x,'log-ratio difference divided by binomial delta-method SE',math.log(z1*a/(z2*b))/sd)
