"""Supplementary checks with alternate numerical methods. No interval claims."""
from verify import Path,ROWS,limits,require,re,ball
import numpy as np
from scipy.interpolate import CubicSpline
from collections import defaultdict
s=Path('logs/linuxB/diagnostic.log').read_text()
require('\nexit 0\n' in s and s.count('radial intertwining and flux PASS')==3,'diagnostic termination')
require(Path('data/scaling.txt').read_text().count(' PASS')==10,'coefficient identities')
ode={}; arb={}
for line in s.splitlines():
 a=line.split()
 if len(a)==5 and a[0] in ('4','2','1'):ode[tuple(map(float,a[:4]))]=float(a[4])
 if line.startswith('J ') and ' amp ' in line:
  b=ball(line.split(' amp ')[1])
  arb[tuple(float(a[k]) for k in (1,3,5,7))]=float(sum(b)/2)
require(len(arb)==len(ode)==12 and arb.keys()==ode.keys(),'ODE count')
e=max(abs(ode[k]-arb[k]) for k in ode)
print("ODE amplitude tests",len(arb),"max absolute discrepancy",e)
require(e<1e-12,'ODE disagreement')
require(not re.search(r'^n \d+ bad [1-9]',s,re.M),'unresolved random radial values')
for l in s.splitlines():
 if l.startswith(('SPINx2','levels ')):print(l);require('violations 0' in l and not re.search('violations [1-9]',l),l)
 if 'violations of the sum' in l:print(l)
require(len(re.findall(r'site vt2\nn \d+ bad 0\nJ \d points 700 violations of the sum 0 violations of the gain 0',s))==3,'control')
require(list(map(int,re.findall(r'site legacy\nn \d+ bad 0\nJ \d points 700 violations of the sum (\d+)',s)))==[126,92,78],'control')
def get(name):
 text=Path('logs/arm/'+name+'.log').read_text()
 require('\nexit 0\n' in text,name)
 out=defaultdict(dict)
 for l in text.splitlines():
  a=l.split()
  if not a or a[0] not in ('dir','tra'):continue
  j,x=int(a[1]),float(a[2])
  field=float(a[a.index("F")+1])
  if a[0]=='tra':field=float(a[4])/x**3
  require(j not in out[a[0],x],'repeat profile')
  out[a[0],x][j]=field
 return text,out
coarse,A=get('profiles')
fine,B=get('refined')
repair,R=get('repair')
require(' bad ' not in coarse,'incomplete coarse profile')
require(all(repair.count('dir '+str(j)+' ')==17 for j in (4,2,1)),'repaired runs')
require(not re.search(r'bad [1-9]\d*\ntra',fine),'unresolved translated values')
require(len(B)==26 and len(A)==25 and len(R)==17,'profile grid')
print('direct finer initial flags',re.findall(r'^n \d+ bad (\d+)$',fine,re.M))
print('using separately repeated direct data with precision retry for every nonfinite radial entry')
for l in repair.splitlines():
 if 'precision' in l:print(l)
B.update(R)
def vector(row):return np.array([row[j] for j in (4,2,1)])
def weight(x):return (1+x*x)**1.5
c=np.array([float(sum(limits()[j])/2) for j in (4,2,1)])
ref={}
for l in Path('data/reference-table.txt').read_text().splitlines():
 a=l.replace('−','-').strip('| ').split('|')
 ref[float(a[0])]=np.array([float(s) for s in a[1:4]])
require(len(ref)==17,'reference comparison count')
for chart in ['dir','tra']:
 dif=[abs(vector(B[k])/vector(A[k])-1) for k in A if k[0]==chart]
 print(chart,'max |fine/coarse-1|',np.max(dif,axis=0))
print('overlap at 3, F(tra)/F(dir)-1',vector(B['tra',3])/vector(B['dir',3])-1)
allx=sorted(set(x for _,x in B))
F={x:vector(B['dir' if x<=3 else 'tra',x]) for x in allx}
err=[abs(F[x]/ref[x]-1) for x in ref]
print('17 published points max |new/reference-1|',np.max(err,axis=0))
require(np.max(err)<.003,'sample disagreement')
print('xi F2 F1 Fhalf SM1 SM3 WSM1 WSM3 Ncrit')
ratios=[]
for x,z in F.items():
 g,p,w=z
 u,v=g+p+w,g+p+3*w
 q='none' if w>=0 else f'{(g+p)/-w:.6f}'
 if w<0:ratios.append((g+p)/-w)
 print(f'{x:g}',*(f'{n:.8e}' for n in (g,p,w,u,v,u*weight(x),v*weight(x))),q)
print('threshold decreases within displayed sequence',bool(np.all(np.diff(ratios)<0)))
for n in [1,3]:
 print('N',n,'sample max fractional loss',max(-(p+n*w)/g for g,p,w in F.values()),'equatorial fractional gain',(F[0][1]+n*F[0][2])/F[0][0])
for j in (1,2):
 print('matter sign transitions on sampled grid',j,[(x,y) for x,y in zip(allx,allx[1:]) if F[x][j]*F[y][j]<0])
for x in [40,100,200,400]:print('x * (x^3 F - c) at',x,x*(x**3*F[x]-c))
# Interpolate weighted samples on the direct grid and scaled samples in reciprocal latitude.
D=sorted(x for x in F if x<=5)
T=sorted([x for k,x in B if k=='tra'],reverse=True)
SD=CubicSpline(D,np.array([weight(x)*F[x] for x in D]))
ST=CubicSpline([0]+[1/x for x in T],np.array([c]+[vector(B['tra',x])*x**3 for x in T]))
cnt=0;inter=0;minimum=1
for (r,l,h),v in ROWS.items():
 lo,hi=l/1000,h/1000
 a=np.linspace(lo,hi,17)
 target=np.array(v)/1e6
 if r:
  direct=[vector(B['tra',x])*x**3 for x in T if lo<=x**-.5<=hi]
  if lo==0:direct.append(c)
  vals=ST(a*a)
 else:
  direct=[F[x] for x in D if lo<=x<=hi]
  vals=SD(a)/weight(a)[:,None]
 for z in direct:
  require((target<=z).all(),'sample violation',r,l,h)
  cnt+=3
 minimum=min(minimum,np.min(vals-target))
 inter+=3
print('sample/row comparisons incl. 3 limit checks',cnt,'interpolated component rows',inter,'minimum spline slack',minimum)
require(minimum>0,'interpolation check')
sensitivity,alt=get('sensitivity')
checks=0
for (r,l,h),v in ROWS.items():
 if r:continue
 x=(l+h)/2000
 z=vector(alt['dir',x])
 require((z>=np.array(v)/1e6).all(),'sensitivity midpoints',x)
 checks+=3
print('separate varied-discretization direct midpoint checks',checks)
require(checks==156,'midpoints')
for x in [0,.528,.529,.530,.531,.63,.631,.632,.633,.634,3]:
 print('sensitivity',x,vector(alt['dir',x]))
print('varied grid at 3 vs. translated at 3',vector(alt['dir',3])/vector(B['tra',3])-1)
print("PASS diagnostic comparisons only")
