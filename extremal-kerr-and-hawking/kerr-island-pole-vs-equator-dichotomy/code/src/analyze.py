"""Numerical diagnostics and creation of exact decimal source data."""
from pathlib import Path
import numpy as np, math
from numpy.polynomial import legendre as leg
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from collections import defaultdict
from decimal import Decimal as D, getcontext
getcontext().prec=60
mix={'grav':(0,0,0,1),'photon':(0,0,1,0),'pg':(0,0,1,1),'light':(0,3,1,1),'full':(4,45,12,1),'scalar':(1,0,0,0)}
centres={'grav':(.855,.8404),'photon':(.9184,.9083),'pg':(.8728,.858),'light':(.897,.882),'full':(.9315,.921),'scalar':(.9488,.9429)}
spins=[0,1,2,4]
data=defaultdict(list)
for row in open('evidence/moments.txt'):
 r,a,h,l,L,n,*b=row.split()
 assert len(b)==40 and all(math.isfinite(float(z)) for z in b)
 data[r,round(float(a),7),int(h)].append([D(x) for x in b])
assert len(data)==len(open('evidence/jobs.txt').readlines())
def totals(r,a,c):
 return [sum(c[spins.index(h)]*sum(v[j] for v in data[r,a,h]) for h in spins if c[spins.index(h)]) for j in range(40)]
def state(r,a,c):
 w=np.array(totals(r,a,c),float)
 s=math.sqrt(1-a*a);q=s*s*(1-s)/(4*(1+s))
 n=24; L=np.arange(0,2*n,2);H=np.diag(L*(L+1)+s-q)
 for j,l in enumerate(L):
  u=leg.legmulx(leg.legmulx([0]*l+[1]))[::2][:n]
  H[:len(u),j]+=q*u
 M=w[6:].reshape(2,17)
 y=np.linalg.solve(H,np.pad(-M.T*(2*L[:17]+1)[:,None]/math.pi,((0,n-17),(0,0)))).T
 def poly(b):return leg.Legendre(np.column_stack((b,np.zeros(n))).ravel())
 Y=[poly(y[0]),poly(y[1]),poly(y[0]+y[1])]
 return w[:6],Y
def pack():
 out=open('evidence/sources.txt','w')
 roots=open('evidence/numeric.csv','w');print('species,transition,pole,area,equator',file=roots)
 for name,c in mix.items():
  for j,ctr in enumerate(centres[name]):
   tag=['QA','HE'][j]
   arr=[]
   for i in range(-4,5):
    a=round(ctr+.0006*i,6)
    w,y=state('main',a,c)
    mu=totals('main',a,c)[6+17*j:23+17*j]
    # HE uses the negative of the displacement so both transitions increase.
    print(name,tag,'%.6f'%a,*[v*(-1)**j for v in mu],file=out)
    arr.append([a,y[j](1),float(mu[0]),y[j](0)])
   arr=np.array(arr)
   res=[]
   for i in (1,2,3):
    sp=CubicSpline(arr[:,0],arr[:,i]);res.append(brentq(sp,arr[0,0],arr[-1,0]))
   print(name,tag,*['%.9f'%v for v in res],sep=',',file=roots)
   print(name,tag,'pole area equator',*['%.9f'%v for v in res])
  for a in [.5,.85,.8718,.8727,.8737,.9,.95]:
   w,y=state('main',a,c)
   U=totals('main',a,c)
   for typ,mu in [('D',U[6:23]),('Q',[u+v for u,v in zip(U[6:23],U[23:])])]:
    print(name,typ,'%.6f'%a,*mu,file=out)
   k=math.sqrt(1-a*a)/(2*(1+math.sqrt(1-a*a)))
   print('  %.4f G %.10g A %+.10g D(p;e) %+.10g %+.10g Q(p;e) %+.10g %+.10g'%(a,w[5]/k,(w[3]+w[4])/k,y[0](1),y[0](0),y[2](1),y[2](0)))
   if name=='pg' and a==.8727:
    print('  cap angle',math.degrees(math.acos(brentq(y[0],0,1))))
  test={'grav':.855,'photon':.9184,'pg':.8727,'light':.897,'full':.9315,'scalar':.9488}[name]
  # High-order check relative to a cubic in a, since a few test knots are off-grid.
  kn=np.array([round(centres[name][0]+.0006*i,6) for i in range(-4,5)])
  arr=np.array([[p(x) for p in state('main',a,c)[1] for x in [1,0]] for a in kn])
  coarse=CubicSpline(kn,arr)(test)
  fine=np.array([p(x) for p in state('fine',test,c)[1] for x in [1,0]])
  print('  L18 q16 minus L14 q12 at',test,'D,H,Q (p,e)',*(f'{x:+.4g}' for x in fine-coarse))
  for h,coef in zip(spins,c):
   if coef:
    w=np.array(data['fine',test,h],float)
    print('   h',h/2,'unweighted kA normal, sub-sync, total',*['%+.9g'%x for x in [w[:,3].sum(),w[:,4].sum(),w[:,6].sum()]],'lowest l %+.9g'%w[0,6])
 out.close();roots.close()
def pages():
 # Evolve accumulated entropy / M² with s as independent variable. Avoid divisions by a near 0.
 for name in ['pg','light','full']:
  c=mix[name];ap=centres[name][0]
  for form in ('cubic','pchip'):
   A=sorted({a for r,a,h in data if r=='page'},reverse=True)
   W=np.array([totals('page',a,c)[:3] for a in A],float)
   S=np.sqrt(1-np.array(A)**2)
   W[:-1,1]/=A[:-1];W[-1,1]=(4*W[-2,1]-W[-3,1])/3
   F=(CubicSpline if form=='cubic' else PchipInterpolator)(S,W)
   for a0 in [.9,.998,1.]:
    # R=Sr/M², b=-log(M), t
    def fun(s,y):
     f,g,H=F(s);u=s*f/((1-s*s)*(g-2*f))
     return [(H/f+2*y[0])*u,u,math.exp(-3*y[1])/f*u]
    def event(s,y):return y[0]-2*math.pi*(1+s)
    event.terminal=True
    v=solve_ivp(fun,(math.sqrt(1-a0*a0),.99999),[0,0,0],method='DOP853',rtol=1e-10,atol=1e-12,events=event,dense_output=True,max_step=.004)
    s=v.t_events[0][0];r,b,t=v.y_events[0][0]
    acrit=[.87175,.89535,.93111][['pg','light','full'].index(name)]
    print(name,form,a0,'Page spin %.8f M %.7f time %.7g t_exit/tP %.7g'%(math.sqrt(1-s*s),math.exp(-b),t,v.sol(math.sqrt(1-acrit*acrit))[2]/t if a0>acrit else 0))
if __name__=='__main__':pack();pages()
