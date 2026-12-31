"""Recombine independent fits at alternate gains and trial counts using the saved independent log."""
import math
from pathlib import Path
import numpy as np
from scipy.stats import norm,chi2
from scipy.special import roots_legendre
import os
lines=Path('logs/sky.log').read_text().splitlines()
def extract(label):
 row,=[r for r in lines if r.startswith(label)]
 return [float(i) for i in row[len(label):].split()]
z=norm.ppf(.95)
def combine(a,b,c,d,rs,rh):
 v=1/((rs/b)**2+(rh/d)**2)
 m=v*(a*rs/b**2+c*rh/d**2)
 return m, math.sqrt(v),max(0,m)+z*math.sqrt(v)
for j in range(2):
 a,_,_,b,*_=extract('S5.'+str(j)+' hat,se,pem,aug,UF,projection,imag,guard')
 expect=extract('joint '+str(j))
 for key in ['PDF native','stored']:
  c,d,_,_=extract('HoloShift.'+str(j)+' '+key+' hat se Z UF')
  for rs,rh in [(1,1),(1,.5),(.5,1),(0,1),(1,0)]:
   l=combine(a,b,c,d,rs,rh)
   print('IR',j,key,'S5 and Holometer multipliers',rs,rh,'hat se UF',*l)
   if (rs,rh)==(1,1) and key=='stored':
    assert np.allclose(l,np.array(expect)[[0,1,3]],rtol=1.e-13,atol=0.)
    print('S5 weight fraction',(l[1]/b)**2)
   if j and rh==.5:assert l[2]>1.
# Recompute the O4 grid limiting factors from the four saved independent reductions.
# Broader union bounds need no independence across templates, sites or frequencies.
pi=math.pi;c=299792458;lp=math.sqrt(8*pi*6.67430e-11*1.054571817e-34/c**3)
r,w=roots_legendre(18);r=(r+1)/2;w/=2
for path in sorted(Path('evidence').glob('?_O4?.txt')):
 f,_,y,n=np.loadtxt(path).T
 x=f*(2*pi*4000/c)
 def T(k):
  q=math.sqrt(3)*k/pi
  K=np.sinc(q*(r-r[:,None]))-np.sinc(q*np.hypot(r,r[:,None]))
  v=w*np.cos(k*(1-r))
  return math.sqrt(3)*lp/(4*pi**2*c)*(v@K@v)
 t=np.array([T(k) for k in x])
 for j in [0,1]:
  u=y/t*(1+j/x**2)
  a=[min(u*2*n/chi2.ppf(.05/k,2*n)) for k in [1,89,356,712]]
  print(path.stem,j,'trials 1 89 356 712',*a)
  key=path.stem+(' ir' if j else ' no')+' median/sim/Hz/2k'
  assert math.isclose(a[1],extract(key)[1],rel_tol=1.e-11) and 1<a[1]<a[2]<a[3]
# Independent input compression from a standard table parser, and exact low-frequency comparison.
s=np.loadtxt(Path(os.environ['T'])/'data/s5.txt')
f,y,b,e=s.T[:4]
C=3*(68000/3.0856775814913673e22)**2/(10*pi*pi*900**3)
print('broadband',*(np.average(h,weights=e**-2) for h in (y,b)),sum(e**-2)**-.5)
print('lp tP C3 official flat PSD',lp,lp/math.sqrt(8*pi)/c,C,.00077*C)
