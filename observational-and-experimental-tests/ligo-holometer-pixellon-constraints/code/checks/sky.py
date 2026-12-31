"""Average exact complex arm amplitudes over propagation directions. Raw releases first."""
import numpy as np, os, re, pymupdf, math
from pathlib import Path
from scipy.stats import norm,chi2
from scipy.special import roots_legendre
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
from scipy.integrate import quad
from flint import arb
T=Path(os.environ.get('T','.'));D=T/'data';live=Path('scratch')
values={k:float(arb(v).mid()) for k,v in (l.split('\t') for l in Path('evidence/arm64.tsv').read_text().splitlines() if '\t' in l)}
def agree(key,x,rtol=1.e-9):
 assert np.isclose(values[key],x,rtol=rtol,atol=0),(key,values[key],x)
def validreject(name,call):
 try:call()
 except AssertionError as e:print('REJECT',name,str(e)[:140]);return
 raise ArithmeticError(name)
pi=np.pi;c=299792458.;s=1/np.sqrt(3);tp=np.sqrt(1.054571817e-34*6.67430e-11/c**5)
F=tp*np.sqrt(8*pi)/(4*pi**2*s)
Z=norm.ppf(.95)
def power(f,L,M=None,shift=0,n=16):
 if M is None:M=L
 z,w=roots_legendre(n);phi=np.arange(4*n)*pi/(2*n)
 a=(np.sqrt(1-z*z)[:,None]*np.exp(1j*phi)).ravel()/s
 w=w.repeat(len(phi))/(2*len(phi))
 def arm(x,m):
  h=x*(m-1)/2;k=h+x
  return (np.exp(1j*k)*np.sinc(h/pi)+np.exp(1j*h)*np.sinc(k/pi))/2
 def D(x):return arm(x,a.real)-arm(x,a.imag)
 def one(k):
  q=D(k*L);r=D(k*M) if M!=L else q
  return (w*(q*r.conj()*np.exp(1j*k*shift*(a.real+a.imag))).real).sum()/2
 return F*np.array([one(2*pi*v/c) for v in f])
def fit(t,y,e):
 r=t/e;se=1/np.linalg.norm(r)
 h=np.dot(r,y/e)*se**2
 return h,se
def cal(h,v):
 # Marginal posterior under the ORIGINAL gain distribution, not tilted weights.
 a=math.sqrt(math.log((1+.102**2)*(1+.103**2)))
 from scipy.special import ndtr
 def cdf(t):
  def kernel(y):
   u=math.exp(y*a-a*a/2)
   return (ndtr((t*u-h)/v)-ndtr(-h/v)-.95*ndtr(h/v))*math.exp(-y*y/2)/u
  return quad(kernel,-12,12,epsabs=1e-13)[0]
 return brentq(cdf,0,9*v)
def uf(h,v):return max(0,h)+Z*v
def M(x):return x*x/(1+x*x)
arr=[]
for i,row in enumerate(next(live.glob('Fig6Left*')).read_text().splitlines()[1:]):
 f,y,b,se=row.split()
 assert float(f)==460+i/4
 if se=='Inf':assert y==b=='NaN';continue
 a,g=(complex(v.replace('i','j')) for v in [y,b])
 arr.append((float(f),a.real,g.real,float(se),a.imag,g.imag))
assert i==2160 and len(arr)==1749
assert np.array_equal(arr,np.loadtxt(D/'s5.txt'))
f,y,b,e,im,ip=np.array(arr).T
bands=[460,537,628,733,856,1000]
published=[[-.34,-1.23,5.69],[8.56,-1.98,7.03],[-26.5,-5.88,9.66],[2.76,-3.91,11.3],[.21,-1.41,13.2]]
w=1/e**2
def summary(mask):
 return 1e4*np.array([np.average(q[mask],weights=w[mask]) for q in (y,b)]+[sum(w[mask])**-.5])
for j in range(5):
 sel=(f>=bands[0] if j==0 else f>bands[j])&(f<=bands[j+1])
 r=summary(sel);print(bands[j:j+2],sum(sel),r)
 assert [round(a,2 if abs(a)<10 else 1) for a in r]==published[j]
assert np.array_equal(np.loadtxt(D/'s5_table.txt'),np.column_stack((bands[:-1],bands[1:],published)))
broad=summary(f>0)*1e-4;print('broad',broad,'chi2',sum((y/e)**2),'cal95',cal(broad[0],np.hypot(*broad[1:])))
C=3*(68000/3.0856775814913673e22)**2/(10*pi*pi*900**3)
t=power(f,4000,2000,n=8)/C
x=2*pi*f*4000/c
rho=t*C/np.sqrt(power(f,4000,n=8)*power(f,2000,n=8))
rat=M(x/np.sqrt(2))/np.sqrt(M(x)*M(x/2))
print('S5 unfiltered response coherence extrema',min(rho),max(rho),'geometric IR cross with individual IR autos',min(rat*rho),max(rat*rho))
assert np.all(rat*rho>1)
validreject('geometric cross with separate auto cutoffs',lambda:np.testing.assert_array_less(rat*rho,1.))
s5=[]
for j,fac in enumerate([1,M(x/np.sqrt(2)),np.sqrt(M(x)*M(x/2)),M(x/2),M(x)]):
 k='S5.'+str(j);u=t*fac
 h,v=fit(u,y,e);p=fit(u,b,e)[0];g=np.hypot(v,p);a=uf(h,g)
 z=.00077/np.average(u,weights=w)
 for name,val in [('direct.hat',h),('direct.se',v),('environment.hat',p),('imag.hat',fit(u,im,e)[0]),('aug95',a),('project_raw',z)]:agree(k+'.'+name,val)
 print(k,'hat,se,pem,aug,UF,projection,imag,guard',h,v,p,g,a,z,fit(u,im,e)[0],h+Z*v+fit(u,abs(b),e)[0])
 if j<2:
  sel=(f<=628)|(f>733)
  print('cal95',cal(h,g),'drop (628,733]',fit(u[sel],y[sel],e[sel]))
  sel=(f<628)|(f>=733)
  print('drop [628,733)',fit(u[sel],y[sel],e[sel]))
  s5.append([h,g])
validreject('S5 two-sided template',lambda:agree('S5.0.direct.se',fit(t/2,y,e)[1]))
validreject('S5 omit PEM',lambda:agree('S5.0.aug95',uf(*fit(t,y,e))))
validreject('S5 change one error',lambda:agree('S5.0.direct.se',fit(t,y,e*np.where(f==460,1.1,1))[1]))
validreject('S5 IR as amplitude',lambda:agree('S5.1.direct.se',fit(t*M(x/np.sqrt(2))**2,y,e)[1]))
# Parse untransformed strokes directly from the Form XObject. Axes read from PDF grid lines.
pdf=pymupdf.open(live/'1703.08503.pdf')
stream=pdf.xref_stream(next(a[0] for a in pdf[3].get_xobjects() if a[1]=='Im2')).decode('latin1')
for tag,color,zero in [('imag','1 0.2 1 RG',107.35611),('real','0 0.4 1 RG',263.160169)]:
 a=stream.split(color,1)[1].split('S\n\nS\n\nS\n\nS\n\nS\n\nS')[0]
 pts=re.findall(r'([\d.]+) ([\d.]+) m\s+\1 ([\d.]+) l',a)
 arr=np.array([[(float(x)-98.199416)*8/(672.230952-98.199416),((float(y)+float(h))/2-zero)/85.921356,(float(h)-float(y))/171.842712] for x,y,h in pts])
 assert len(arr)==76 and arr[-1,0]>8,len(arr)
 raw=arr[:-1]; wh=raw[:,0]>=1
 ds=np.loadtxt(D/('holo_'+tag+'.txt'))
 dev=np.abs(raw-ds).max(axis=0);print('PDF core',tag,len(raw),wh.sum(),'delta',dev,'dropped',arr[-1,0])
 assert max(dev)<4e-6 and sum(wh)==71
 np.savetxt('evidence/fig2_'+tag+'.txt',raw)
 f,y,e=raw[wh].T
 print('mean sd chi',np.average(y,weights=e**-2),np.std(y),sum((y/e)**2))
 if tag=='imag':continue
 for centered in [True,False]:
  for exact in ([True] if centered else [True,False]):
   f,y,e=(raw if exact else ds)[wh].T
   x=2*pi*f*1e6*39.06/c
   p=power(f*1e6,39.06,shift=0 if centered else .63,n=24)/tp
   for j in ([0,1] if centered or exact else [0,1,.3,2,3,5,10]):
    u=p*x**2/(x**2+j**2)
    h,v=fit(u,y,e);z=(1-h)/v
    k=('Holo.' if centered else 'HoloShift.')+str(j)
    agree(k+'.z1',z,1e-4 if exact else 1e-10)
    print(k,'PDF native' if exact else 'stored','hat se Z UF',h,v,z,uf(h,v))
    if centered or exact or j not in (0,1):continue
    loo=[]
    for i in range(len(f)):
     a,b,d=[np.delete(q,i) for q in (u,y,e)]
     m,r=fit(a,b,d);loo.append((1-m)/r)
    print('LOO',min(loo),max(loo),'if spectrum two-sided',2*uf(h,v),(.5-h)/v)
    H,G=fit(np.ones(2),np.array([s5[j][0],h]),np.array([s5[j][1],v]))
    U=uf(H,G);agree('S5.'+str(j)+'.joint.floor95',U)
    print('joint',j,H,G,H+Z*G,U)
    if not j:
     validreject('strict 0.03191',lambda:np.testing.assert_array_less(U,.03191))
     validreject('Holo drop offset',lambda:agree('HoloShift.0.z1',values['Holo.0.z1']))
r=np.loadtxt(live/'holo_data_PRL2016.csv',delimiter=',')
assert r.shape==(2413,6)
r=r[(r[:,0]>=1)&(r[:,0]<=10)]
assert np.array_equal(r[:,[0,3,5,4]],np.loadtxt(D/'PRL.txt'))
f,_,_,y,im,v=r.T
k=.0287*np.sqrt(v[1:]*v[:-1])*(np.diff(f)<.005)
cov=diags([k,v,k],[-1,0,1],format='csc')
p=power(f*1e6,39.06,shift=.63,n=22)*39.06**2
for j in range(2):
 u=p*(M(f*1e6*2*pi*39.06/c) if j else 1)
 w=spsolve(cov*1e80,u*1e40);g=sum(w*u*1e40)**-.5;h=sum(w*y*1e40)*g*g
 print('PRL sparse',len(f),j,h,g,uf(h,g))
 agree('PRL.corr'+str(j)+'.floor95',uf(h,g))
grid=np.arange(500,4901,50)
P=power(grid,4000,n=10)
for j,model in enumerate(['no','ir']):
 t=P*(M(2*pi*grid*4000/c) if j else 1)
 for path in sorted(Path('evidence').glob('?_O4?.txt')):
  f,m,q,n=np.loadtxt(path).T;assert np.array_equal(f,grid)
  U=q/t*(2*n)/chi2.ppf(.05/len(grid),2*n)
  print(path.stem,model,'median/sim/Hz/2k',min(m/t),min(U),grid[U.argmin()],min(U[f<=2000]))
  key=path.stem+'.'+model
  for col,y in [('median',m/t),('sim95',U)]:
   for cut in (4900,2000):
    a=y[f<=cut]
    agree(key+'.'+col+'.'+str(cut),min(a))
    agree(key+'.'+col+'.'+str(cut)+'.Hz',grid[a.argmin()])
  if not j and path.stem=='H_O4b':
   validreject('O4 no trial correction',lambda:agree('H_O4b.no.sim95.4900',min(q/t*2*n/chi2.ppf(.05,2*n))))
 for name in ['H1','L1']:
  f,x=np.loadtxt(live/('O3_'+name+'.txt')).T
  r=[np.median(x[np.abs(f-i)<32]**2) for i in grid]/t
  print('O3',name,model,min(r),grid[np.argmin(r)])
for l,f in [(5,15.6),(5,17.6),(7,17)]:
 t=power([f*1e6],l)[0]
 for ir in (False,True):
  a=l*np.sqrt(t*(M(2*pi*l*f*1e6/c) if ir else 1))
  agree('GQuEST.'+str(l)+'.'+str(int(f*1e6))+('.ir' if ir else ''),a)
  print('GQuEST',l,f,ir,a)
