"""Cross-check via fixed quadrature, open-data likelihoods and secondary reference computations."""
import numpy as np
from scipy.special import roots_legendre, j0, ndtr, roots_hermitenorm
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import quad
from scipy.stats import gamma
from pathlib import Path
C=299792458.;G=6.67430e-11;HB=1.054571817e-34
pi=np.pi;lp=np.sqrt(8*pi*HB*G/C**3);tp=lp/(C*np.sqrt(8*pi))
factor=lp*np.sqrt(3)/(4*pi*pi*C)
def K(x,b=1.,offset=0.,n=32):
 u,w=roots_legendre(n);u=(u+1)/2;w=w/2
 r=u[:,None];s=u[None,:]*b
 d=np.hypot(r-s+offset,offset)
 a=np.hypot(r+offset,s-offset)
 def response(x):
  q=x*np.sqrt(3)/pi
  return ((np.sinc(q*d)-np.sinc(q*a))*(w*np.cos(x*(1-u)))[:,None]*(w*np.cos(x*b*(1-u)))[None,:]).sum()
 return np.array([response(k) for k in np.atleast_1d(x)])
def sig(f,L=4000,ir=False):
 x=2*pi*f*L/C
 return factor*K(x)*(x*x/(1+x*x) if ir else 1.)
def kin(x):return x*x/(1+x*x)
def fit(y,e,t):
 h=(t*y/e**2).sum()/(t**2/e**2).sum()
 se=1/np.sqrt((t*t/e**2).sum())
 return h,se
def cal(h,s):
 z,w=roots_hermitenorm(96)
 v=np.log((1+.102**2)*(1+.103**2));g=np.exp(np.sqrt(v)*z-1.5*v)
 return brentq(lambda a:(w*ndtr((a*g-h)/s)).sum()/w.sum()-1+.05*ndtr(h/s),0,10*s)
print('constants',lp,tp)
for ir in (False,True):
 fun=lambda x:float(-np.sqrt(12)*K(x)[0]*(kin(x) if ir else 1.))
 x=minimize_scalar(fun,bounds=(1,2.1),method='bounded').x
 print('peak',ir,x,-fun(x),np.sqrt(-fun(x)*lp/(8*pi*pi*C)), 'approx reduced,bare',np.sqrt(np.array([lp,tp*C])/(8*pi*pi*C)))
 grid=np.linspace(0,60,1501)
 from scipy.integrate import simpson
 R=np.sqrt(12)*K(grid,n=132)*(kin(grid) if ir else 1.)
 print('ratio at 60',simpson(R,x=grid)/(4*pi*pi),'x*shape tail',R[-1]*60)
 for name in ['H1','L1']:
  f,S=np.loadtxt('data/O3_'+name+'.txt').T
  g=np.arange(500,4901,50)
  med=np.array([np.median(S[abs(f-k)<32]**2) for k in g])
  ratio=med/sig(g,ir=ir)
  print('O3',name,ir,ratio.min(),g[ratio.argmin()],np.sqrt(med[[10,30,50]]))
 for fn in sorted(Path('data').glob('grid_*.txt')):
  f,m,s,n=np.loadtxt(fn).T;v=sig(f,ir=ir);sim=s/v*n/gamma.ppf(.05/len(f),n)
  print(fn.name,ir,'running',min(m/v),'sim95',min(sim),'<=2k',min(sim[f<=2000]))
 for tag in ['LIGO','GEO']:
  x,y=np.loadtxt('data/Li_'+tag+'_data.txt').T
  xm,ym=np.loadtxt('data/Li_'+tag+('_IR' if ir else '_noIR')+'.txt').T
  if tag=='LIGO':f=100*10**((x-163.584)/83.197);ppd=30.584
  else:f=10*10**((x-359.085)/72.299);ppd=(224.74-194.431)/(545.274-361.24)*72.299
  mask=f>500
  ratio=10**(2*(np.interp(x,xm,ym)-y)/ppd);j=np.where(mask)[0][np.argmin(ratio[mask])]
  print('Li traced',tag,ir,f[j],ratio[j])
  if tag=='LIGO':
   ratio2=(10**(-24+(406.664-y[mask])/ppd))**2/sig(f[mask],ir=ir)
   print('Li absolute ratio',min(ratio2),'at',f[mask][np.argmin(ratio2)],'model compare',np.median(ratio2/ratio[mask]))
 x,y=np.loadtxt('data/Jia.txt').T
 f=100*10**((x-280.173)/(506.595-280.173));y=10**(-24+(278.054-y)/(278.054-134.91))
 g=np.arange(320,980,20);asd=np.array([np.median(y[(abs(f-k)<25)&(f<990)&(f>300)]) for k in g])
 r=asd**2/sig(g,ir=ir);print('Jia',ir,r.min(),g[r.argmin()])
 f,y,e=np.loadtxt('data/holo_real.txt').T;ok=f>=1
 x=2*pi*f[ok]*1e6*39.06/C
 for d in [0,.63/39.06]:
  v=factor/tp*K(x,offset=d)*(kin(x) if ir else 1.)
  h,s=fit(y[ok],e[ok],v)
  print('Holometer',ir,d,h,s,(1-h)/s)
  y1=y[ok];e1=e[ok];leaves=[]
  for j in range(len(x)):
   mask=np.arange(len(x))!=j
   a,b=fit(y1[mask],e1[mask],v[mask]);leaves.append((1-a)/b)
  print('leave one out Z',min(leaves),max(leaves))
 f,y,e,s,im,_=np.loadtxt('data/s5.txt').T;h0=68000/3.0856775814913673e22
 norm=3*h0**2/(10*pi*pi*900**3)
 x=2*pi*f*4000/C
 v=factor*K(x,b=.5)*(kin(x/np.sqrt(2)) if ir else 1)/norm
 for t in (np.ones_like(v),v):
  h,se=fit(y,s,t);env=fit(e,s,t)[0];aug=np.hypot(se,env)
  print('S5',ir,'flat' if t[0]==1 else 'matched',h,se,env,aug,cal(h,aug))
  print('S5 flat conversion',7.7e-4/np.average(t,weights=s**-2))
  print('S5 whitened rms, neighbor corr',np.std(y/s),np.corrcoef((y/s)[:-1],(y/s)[1:])[0,1])
  print('S5 leave 628-733 out',fit(*[z[(f<628)|(f>=733)] for z in [y,s,t]]))
 print('S5 analytic low 460',7.7e-4*norm/(np.sqrt(3)/4*lp*8e6*460**2/C**3*(kin(2*pi*460*np.sqrt(8e6)/C) if ir else 1)))
 a,b=460,1000
 g=np.linspace(a,b,2000);p=np.sqrt(3)*lp*8e6*g*g/(4*C**3)
 print('S5 reference discrete',7.7e-4*norm/np.average(p*(kin(2*pi*g*np.sqrt(8e6)/C) if ir else 1),weights=g**-4))
L=1.83
f=np.linspace(13e6,80e6,68)
print('QUEST bin', (3e-20)**2/(L**2*sig(f,L).max()))
f=np.linspace(1e6,2e8,400);T=9/(2*(f[1]-f[0])*np.sum((sig(f,L)*L**2/4e-38)**2))
print('QUEST ideal days yr',T/.6**2/86400,T/.1**2/31560000)
print('LPF',(32e-15/.376)**2/(factor/2))
for f in [1e3,1e6,2e6,8e6,15.46e6,17e6]:
 p=np.sqrt(3)*2*pi*f/C
 print('bath kg/m3',f,p,HB*p**3/(36*pi**3*lp*C))
for D in (1.25e25,1.9e9*9.4607e15):
 dl=np.sqrt(D*lp/(16*pi*pi)*np.log(D));print('timing',D,dl,dl/C,2*pi*250*dl/C)
def kernelI(u):
 return quad(lambda r:quad(lambda t:(1-j0(r*t))/t,0,u)[0],0,1)[0]
for f in [130000,2e6,8e6,17e6,36e6]:
 D=2.2e9*9.4607304725808e15;u=np.sqrt(2)*2*pi*f*46.6/C
 print('PDS independent',f,-np.log(.8)*(2.2e-6/(2*pi))**2/(D*lp/(8*pi*pi)*kernelI(u)))
# finite longitudinal extent test. Dimensionless pD = Q. Integrate over p first.
# Parallel segments, length D, spacing rho. Difference at equal longitudinal coordinates.
# Integral over t=|r-r'|, integrate cos(cs*p*t)*sinc(p*R) analytically.
from scipy.special import sici
def finite(Q,b):
 cs=1/np.sqrt(3)
 def W(t,R):
  return (sici(R+cs*t)[0]+sici(R-cs*t)[0])/(2*R)
 return (2/pi)*quad(lambda t:(1-t/Q)*(W(t,t)-W(t,np.hypot(t,b))),0,Q,limit=4000)[0]
for b in (1.,5.,12.):
 u=np.sqrt(2/3)*b
 target=quad(lambda t:(1-j0(t))/t,0,u)[0]
 print('finite parallel Q=2000,b',b,finite(2000,b),target)
