"""Independent calculation. Only external input to the fit is the science table.
Even-order Bessel sums for annuli, heat-kernel decomposition for vertical forces."""
import os
for key in ['VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
from scipy.special import j0,j1,jv,erfc,gammaincc,roots_legendre
from scipy.optimize import minimize,brentq
from functools import lru_cache
from pathlib import Path
from math import pi
t=Path('.')
run,s,ds,*a=np.loadtxt('.work/torques').T
obs=np.hstack(a[::2]); err=np.hstack(a[1::2])
groups=np.tile(np.digitize(run,[6400,6800,6900]),3)
assert np.bincount(groups[:95]).tolist()==[14,49,13,19]
A,B,C,D=np.repeat(np.array([[.376,.961,.722],[5.046,3.579,2.717],[.824,.979,.324],[-1.216,-4.715,-2.862]]),95,axis=1)
foils=[
 [(13.0032,22.9971,1.4915,.05433,.65749),(13.0046,22.9980,1.4895,.09858,1.19856)],
 [(23.5052,25.9983,9.9809,.05413,.22402),(23.5062,25.9997,9.9837,.09862,.40955)]]
def primitive(x,m):
 # int_0^x t J_m = x J_(m+1) + m (1-J0 - 2*sum_{even 2..m} J_i).
 # Upward recurrence only in the oscillatory region.
 z=x[x>=m+1]
 prev=j0(z); now=j1(z); h=1-prev
 for l in range(1,m+1):
  prev,now=now,(2*l/z)*now-prev
  if l%2==0:h-=2*prev
 u=x[x<m+1]
 low=u*jv(m+1,u)+m*(1-j0(u)-2*jv(np.arange(2,m+1,2)[:,None],u).sum(0))
 low[u<m/3]=0
 return np.r_[low,z*now+m*h]
def spectral(m,k,dk,p):
 n=120 if m==120 else 18
 ep=.0002+.0004*p
 result=dk*8*pi**2*66.743*m
 for lo,hi,b,h,mass in foils[n!=120]:
  angle=b*pi/180+2*np.arctan(2*ep/(lo+hi))
  area=((hi+ep)**2-(lo-ep)**2)/2
  rho=mass/(n*h*angle*area)-.001162
  annulus=(primitive((hi+ep)*k,m)-primitive((lo-ep)*k,m))/k**2
  result=result*annulus*rho*n*np.sin(m*angle*.5)/(pi*m)
 return result
# Unsmoothed response on a midpoint mesh, interpolate at actual gaps (no log spline).
step=.055
k=np.arange(step/2,700,step)
ez=np.arange(-2,3,dtype=float)
z=6*np.cos(np.arange(10)*np.pi/9)
iv=np.linalg.inv(np.vander(z,len(z),increasing=True))
sep=(s[:,None]+3.9+1.4*z).reshape(-1,1)/1000
modes=[120,18,54]
sp=[]; newton=[]; th=[]
for m in modes:
 h,b=[u[3] for u in foils[m!=120]]
 th.append((h,b))
 raw=np.array([spectral(m,k,step,e) for e in ez])
 spec=np.linalg.solve(np.vander(ez,5,increasing=True),raw).T.copy()
 sp.append(spec)
 base=(np.expm1(-k*h)*np.expm1(-k*b)/k**2)[:,None]*spec
 newton.append(np.vstack([np.einsum('ij,jk->ik',np.exp(-u*k),base) for u in np.array_split(sep,10)]))
 print('mesh',m,len(k),flush=True)
def interpolate(rows):
 return (iv@np.vstack(rows).reshape(285,len(z),5))
zero=interpolate(newton)
@lru_cache(maxsize=180)
def response(r,name='G'):
 if r==0:return zero
 # e^(-Q^2 R^2)/Q^2 = 1/Q^2 - int_0^(R^2) e^(-Q^2 u) du.
 # Pole form factors correspond to Gamma-distributed heat times.
 n={'G':0,'Y':2,'E':4,'K':1}[name]
 xmax=r*.001*(1 if not n else 9/n**.5)
 x,w=roots_legendre(64 if not n else 128)
 d=(x+1)*xmax*.5
 w=w*xmax/np.sqrt(pi)
 if n:w*=gammaincc(n,n*(d*1000/r)**2)
 mat=np.exp(-(d[:,None]*k)**2)*(w[:,None]*k)
 def vertical(y):
  arg=y/(2*d)
  return 2*d*d*(np.exp(-arg**2)-np.sqrt(pi)*arg*erfc(arg))
 v=vertical(sep); rows=[]
 for i,(h,b) in enumerate(th):
  if i<2:slab=v+vertical(sep+h+b)-vertical(sep+h)-vertical(sep+b)
  rows.append(np.einsum('ij,jk->ik',slab,np.einsum('ij,jk->ik',mat,sp[i])))
 return zero-interpolate(rows)
def predict(p,coef):
 a,b,g=p[:3]
 powers=a**np.arange(10)
 h=(coef@(b**np.arange(5)))
 central=np.einsum('ij,j->i',h,powers)
 deriv=np.einsum('ij,j->i',h[:,1:],powers[:-1]*np.arange(1,10))/1.4
 arg=(B+C*np.exp(.001*D*(np.tile(s,3)+3.9+1.4*a)))*p[groups+3]*.035
 fac=(A+(1-A)*np.cos(arg))*(1+.005*g)
 return fac*central,fac*deriv*np.tile(ds,3)
def fit(c,style='score',start=None,y=obs,penalty=np.zeros(7),keep=None):
 def f(p):
  pred,v=predict(p,c)
  a=((pred-y)/err).reshape(3,-1)
  b=(v/err).reshape(3,-1)
  if style=='shared':
   den=1+(b*b).sum(0)
   loss=(a*a).sum(0)-((a*b).sum(0))**2/den+np.log(den)
  else:
   den=1+b*b;loss=(a*a/den+(np.log(den) if style=='normal' else 0)).ravel()
  if keep is not None:loss=loss[keep]
  return loss.sum()+((p-penalty)**2).sum()
 if start is None:start=np.ones(7)
 def gradient(p):return np.array([f(p+v).imag*1e15 for v in np.eye(7)*1e-15j])
 ans=minimize(f,start,jac=gradient,method='BFGS',tol=3e-7)
 assert max(abs(ans.jac))<.0002,(ans.fun,ans.x,ans.jac)
 ans.x[3:]=abs(ans.x[3:])
 return ans.fun,ans.x
if __name__=='__main__':
 bases={style:fit(zero,style) for style in ['score','normal','shared']}
 print('Newton',bases,flush=True)
 q,p=bases['score'];mu,v=predict(p,zero)
 ref=np.loadtxt(t/'results/newton.csv',delimiter=',',skiprows=1)
 print('Newton pulls chi2',q-p@p,'largest mu difference',max(abs(mu-ref[:,3])))
 assert abs(q-275.11015)<.0001
 def cross(name,style,threshold):
  return brentq(lambda r:fit(response(r,name),style)[0]-bases[style][0]-threshold,26,44,xtol=1.e-7)
 import sys
 fine='fine' in sys.argv
 with open('.work/fine.in' if fine else '.work/bootstrap.in','w') as stream:
  # Narrow-grid coefficients and optima for an independent toy study.
  for r in ([0,39.15,39.25,39.35,39.4] if fine else [0,37,39,39.4,40]):
   coef=response(r)
   val,opt=fit(coef,'normal')
   print('input',r,val-bases['normal'][0],opt,flush=True)
   print(r,val,*opt,file=stream)
   np.savetxt(stream,coef[:,:7,:3].reshape(285,-1))
 if fine:sys.exit(0)
 for name in 'GEYK':
  for style in (['score','normal','shared'] if name!='K' else ['score']):
   for thres in ([2.705543454,3.84,6.17] if style=='score' else [3.84]):
    r=cross(name,style,thres)
    print(name,style,thres,r,flush=True)
    if name=='G' and style=='score' and thres==3.84:
     Path('.work/upper').write_text(str(r))
     assert abs(r-37.0638551)<.0001
 for r in [0,14,24,35.19,35.2,37,37.06,37.07,39,40,55,70]:
  c=response(r)
  vals=[fit(c,start=np.r_[u,-u,u,np.repeat(x,4)])[0]-q for u,x in [(0,1),(-2,.2),(2,2.5)]]
  print('G multistart delta',r,vals,flush=True)
  assert min(vals)>-1e-5 and np.ptp(vals)<1e-5
 print('Asimov',brentq(lambda r:fit(response(r),y=mu,penalty=p)[0]-3.84,37,48))
 for name,subset in [('120 only',np.arange(285)<95),('18 and 54',np.arange(285)>=95),('nominal>=60',np.tile(s,3)+3.9>=60)]:
  def cost(r):return fit(response(r),keep=subset)[0]
  low=min(cost(r) for r in [0,14,20,24,28,30,32,34])
  print(name,cost(0),low,brentq(lambda r:cost(r)-low-3.84,30,58))
