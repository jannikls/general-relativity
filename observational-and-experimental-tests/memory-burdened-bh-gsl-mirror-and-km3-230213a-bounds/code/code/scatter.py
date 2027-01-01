if not __debug__: raise SystemExit("run without -O")
import os,subprocess as sp,csv,numpy as np
from pathlib import Path
from scipy.integrate._ivp import dop853_coefficients as c
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
p=Path('data')
Path('scratch').mkdir(exist_ok=True)
with open('scratch/table.hpp','w') as f:
 for key,arr in [('cc[12]',c.C[:12]),('bb[12]',c.B),('aa[12][12]',c.A[:12,:12])]:
    print('constexpr double '+key+'={'+','.join(map(str,arr.ravel()))+'};',file=f)
sp.run(['c++','-std=c++17','-O3','-Iscratch','code/scatter.cpp','-o','scratch/scatter'],check=True)
def solve(nodes,step):
 inp=''.join(f'{s} {l} {w}\n' for s,l,w in nodes)
 return np.fromstring(sp.check_output(['scratch/scatter',str(step)],input=inp.encode()),sep=' ')
tab=list(csv.DictReader(open(p/'transmissions.csv')))
nodes=[(a['twice_spin'],a['index'],a['w']) for a in tab]
ref=np.array([float(a['lo']) for a in tab])
for h in [.26,.13,.075]:
 g=solve(nodes,h); print('transmissions',len(ref),h,'max relative residual',max(abs(g/ref-1)), 'worst point',nodes[abs(g/ref-1).argmax()],flush=True)
rates={(r['model'],r['quantity']):float(r['lo']) for r in csv.DictReader(open(p/'rates.csv'))}
x,d=roots_legendre(500);w=2.1*(1+x); d*=2.1
spectra=[w];P=H=N=0;sup=np.array([1.,1/2.6528877e28,(1/2.6528877e20)**2]);BH=sup*0
for s,name,count,div in [(0,'scalar',4,1),(1,'helicity',90,1),(2,'photon',24,2),(4,'graviton',2,2)]:
 st=s//2
 ll=[(s,l,t) for l in range(st,18) for t in w if l<=4+3.45*t]
 F=solve(ll,.185); G=np.zeros((18,len(w)));i=0
 for l in range(st,18):
    m=l<=4+3.45*w
    G[l,m]=F[i:i+m.sum()];i+=m.sum()
 e=1 if s!=1 else -1
 mult=np.arange(18)*2+1+(s==1)
 n=G/(np.exp(4*np.pi*w)-e)
 def S(n):return e*(1+e*n)*np.log1p(e*n)-n*np.log(np.maximum(n,1.e-300))
 def reduce(a):return (mult@a)/(2*np.pi)
 y=reduce(n);spectra.append(y)
 pp=d@(w*y);hh=d@reduce(S(n));nn=d@y;P+=count*pp;H+=count*hh;N+=count*nn
 BH+=count*np.array([d@reduce(S(n*t)) for t in sup])
 fine=np.linspace(.01,2,200000);v=CubicSpline(w,y)(fine)
 print(name,'power entropy number',pp,hh,nn,'rel diff',pp*div/rates[name,'P']-1,hh*div/rates[name,'S']-1,'peaks',*[4*np.pi*fine[np.argmax(v*fine**i)] for i in [0,2]],'low coeff',G[st,0]/w[0]**(2*st+2),flush=True)
print('totals',P,H,N,'mean x',4*np.pi*P/N,'nats',H/N,'beta',BH/(4*np.pi*P*sup))
np.savetxt('data/greybody.txt',np.array(spectra).T,header='Romega scalar spinor photon graviton per helicity dN/dtdE')
