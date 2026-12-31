"""Independent Gauss-Legendre ball quadrature with tensor remainder on [0,1]^2."""
import os,math,itertools
from pathlib import Path
from flint import ctx,arb as A
from functools import lru_cache
T=Path(os.environ.get('T','.'))
ctx.prec=320
def read(file):
 rows={}
 for line in file.read_text().splitlines():
  if line.startswith('RUN'):
   b=int(line[3:]);assert b not in rows; rows[b]={}
  else:
   k,v=line.split('\t');z=A(v);assert z.is_finite() and k not in rows[b];rows[b][k]=z
 assert set(rows)=={256,512} and all(len(v)==814 for v in rows.values())
 return list(rows.values())
runs=[r for p in (T/'results',Path('evidence')) for h in ('arm64','linux_a','linux_b') for r in read(p/(h+'.tsv'))]
for u,v in itertools.combinations(runs,2):
 assert u.keys()==v.keys() and all(u[k].overlaps(v[k]) for k in u)
print('12 tables (6 live + 6 archived) x 814, all 66 pair overlaps per key')
def check(k,z):
 assert all(z.overlaps(r[k]) for r in runs),(k,z,runs[0][k])
 assert z.rel_accuracy_bits()>65
 print(k,z.str(28))
pi=A.pi();c=A(299792458);rt=A(3).sqrt()
lp=(8*pi*A('1.054571817e-34')*A('6.67430e-11')/c**3).sqrt()
tp=lp/(8*pi).sqrt()/c
unit=rt*lp/(4*pi**2*c)
z=A(2).sqrt()*A('0.9').erfinv()
@lru_cache(None)
def rule(n,scale,shift):
 q=[((x+1)/2,w/2) for x,w in (A.legendre_p_root(n,j,True) for j in range(n))]
 d=A('0.63')/A('39.06') if shift else A(0)
 b=1/A(scale)
 nodes=[]
 for i,(r,w) in enumerate(q):
  for j,(u,v) in enumerate(q):
   a=(r+d-b*u)**2+d*d;f=(r+d)**2+(b*u-d)**2
   nodes.append((i,j,w*v,(3*a).sqrt() if shift or scale!=1 or i!=j else A(0),(3*f).sqrt()))
 return q,nodes,A(2)*math.factorial(n)**4/((2*n+1)*math.factorial(2*n)**3)
def integral(x,n,scale=1,shift=False):
 q,nodes,err=rule(n,scale,shift)
 l=[(x*(1-r)).cos() for r,w in q]
 m=[(x*(1-r)/scale).cos() for r,w in q]
 y=sum(w*l[i]*m[j]*((x*a).sinc()-(x*b).sinc()) for i,j,w,a,b in nodes)
 rem=err*(((1+rt)*x)**(2*n)+((1+rt)*x/scale)**(2*n))
 return y+A(0,rem)
def fit(y,e,t):
 w=[a/b**2 for a,b in zip(t,e)]
 iv=sum(a*b for a,b in zip(w,t))
 return sum(a*b for a,b in zip(w,y))/iv,1/iv.sqrt()
def endpoint(h,s):
 assert h<0
 return z*s
def rows(name):
 return [[A(i) for i in l.split()] for l in (T/'data'/name).read_text().splitlines() if l and not l.startswith('#')]
f,y,p,e,_,_=zip(*rows('s5.txt'))
a,b,d=zip(*[r for r in rows('holo_real.txt') if r[0]>1])
u=[2*pi*i*4000/c for i in f]; v=[2*pi*i*1000000*A('39.06')/c for i in a]
C=3*(68000/A('3.0856775814913673e22'))**2/(10*pi**2*900**3)
S=[unit*integral(x,10,2)/C for x in u];H=[unit*integral(x,32,1,True)/tp for x in v]
for ir in (0,1):
 t=[s*x*x/(x*x+2*ir) for s,x in zip(S,u)]
 r=[h*x*x/(x*x+ir) for h,x in zip(H,v)]
 m,s=fit(y,e,t);env=fit(p,e,t)[0];g=(s*s+env**2).sqrt()
 l,w=fit(b,d,r); j,q=fit([m,l],[g,w],[A(1),A(1)])
 k='S5.'+str(ir);key='HoloShift.'+str(ir)
 check(k+'.project_raw',A('.00077')/fit(t,e,[A(1)]*len(e))[0])
 for name,val in [('direct.hat',m),('direct.se',s),('sigma_aug',g),('aug95',endpoint(m,g)),('joint.hat',j),('joint.se',q),('joint.floor95',endpoint(j,q))]:check(k+'.'+name,val)
 check(key+'.z1',(1-l)/w);check(key+'.floor95',endpoint(l,w))
 if not ir:assert A('0.03191')<z*q<A('0.03192')
for freq in (2150,4450,4900):
 x=2*pi*freq*4000/c
 t=unit*integral(x,14)
 if freq==4900:check('ASD4900',t.sqrt())
 for tag in ('H_O4a','H_O4b'):
  for model in ('no','ir'):
   k=tag+'.'+model+'.sim95.4900'
   if runs[0][k+'.Hz'].contains(freq):
    m=next(r[2] for r in rows('grid_'+tag+'.txt') if r[0]==freq)
    check(k,m*runs[0][tag+'.factor']/t*(1+(model=='ir')/x**2))
