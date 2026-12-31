"""Descriptive stress tests only. Post-selected bins cannot deliver p-values here."""
import h5py,os,numpy as np
from pathlib import Path
from scipy.stats import kstest
D=Path(os.environ['T'])/'data'
for file in sorted((D/'strain').glob('*.hdf5')):
 tag=file.stem
 with h5py.File(file) as h:
  ok=h['quality/simple/DQmask'][:]%2==1
  data=h['strain/Strain'][:].reshape(-1,16384)[ok]
 assert np.isfinite(data).all()
 fs={'H_O4a':2150,'H_O4b':4450,'L_O4a':3050,'L_O4b':2200}
 nu=fs[tag];j=np.arange(16384);win=np.sin(j*np.pi/16384)**2
 z=(data-data.mean(axis=1,keepdims=True)).dot(win*np.exp(-2j*np.pi*j*nu/16384))
 x=abs(z)**2/np.mean(abs(z)**2)
 print(tag,'no IR minimum',nu,'CV',np.std(x),'KS distance Exp(1)',kstest(x,'expon').statistic,'lag 1 power corr',np.corrcoef(x[:-1],x[1:])[0,1],'8 block means',np.array([a.mean() for a in np.array_split(x,8)]))
 del data
r=np.loadtxt(D/'s5.txt')
x=r[:,1]/r[:,3];idx=np.diff(r[:,0])==.25
print('S5 normalized real power scatter',np.std(x),'lag 1 retained',np.corrcoef(x[:-1],x[1:])[0,1],'true .25Hz lag',np.corrcoef(x[:-1][idx],x[1:][idx])[0,1])
# Weak template robustness under AR(1) errors in the retained-bin index, using exact inverse weights.
from scipy.sparse import diags
from scipy.stats import norm
from scipy.special import roots_legendre
f,y,e,s=r.T[:4];pi=np.pi;c=299792458;lp=8.102701083987416e-35
x=f*2*pi*4000/c
a,w=roots_legendre(12);a=(a+1)*.5;w=w*.5
b=a[:,None]/2
D1=np.sqrt(3)*(a-b)/pi;D2=np.sqrt(3)*np.hypot(a,b)/pi
T=lp*np.sqrt(3)/(4*pi*pi*c)*np.array([(np.cos(u*(1-a))*w*(np.cos(u/2*(1-a))*w)[:,None]*(np.sinc(D1*u)-np.sinc(D2*u))).sum() for u in x])/(3*(68000/3.0856775814913673e22)**2/(10*pi*pi*900**3))
for rho in (-.1,0,.03,.1,.3):
 d=np.full(len(s),1.+rho*rho); d[[0,-1]]=1
 Q=diags([-rho,d,-rho],[-1,0,1],shape=(len(s),len(s)))/(1-rho*rho)
 u=(Q@(T/s))/s
 h=sum(y*u)/sum(T*u);p=sum(e*u)/sum(T*u)
 v=np.sqrt(1/sum(T*u)+p*p)
 print('S5 AR(1) rho,hat,aug,UF',rho,h,v,max(0,h)+norm.ppf(.95)*v)
