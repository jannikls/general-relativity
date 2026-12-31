"""Independent checks of extraction, suppression integrals and interval outputs."""
from pathlib import Path
import math,re,csv,subprocess
from math import sqrt,log,exp,pi
from scipy.integrate import dblquad,quad
from scipy.stats import chi2
import numpy as np
from scipy.optimize import brentq
import hashlib
raw=subprocess.check_output(['pdftotext','-raw','data/raw/lee.pdf','-']).decode()
t=list(csv.reader(open('data/torque.csv')))[1:]
for r in t:
    assert r[0]+' '+' '.join(a+' ± '+b for a,b in zip(r[1::2],r[2::2])) in raw
print('raw vs layout',len(t),'rows identical')
for n in ('torque','angles','efficiency','yukawa'):
    p=Path('data',n+'.csv')
    print(p,hashlib.sha256(p.read_bytes()).hexdigest())
print('epochs',np.bincount(np.searchsorted([6400,6800,6900],[int(r[0][3:7]) for r in t])))
d=np.genfromtxt('data/fig5a.csv',delimiter=',',skip_header=1)[:,-1]
print('Fig5a median and MAD',np.median(d),np.median(abs(d-np.median(d))))
a=.046;L=.376
def F(x):
    return dblquad(lambda y,z:(a-y)*(a-z)*sqrt(x*x+y*y+z*z),0,a,0,a,epsabs=1e-22,epsrel=1e-11)[0]
I=(2*F(a)-2*F(0)-F(L+a)-F(L-a)+2*F(L))/(2*pi)
print('direct LPF cube',I)
assert abs(I/1.0278696711857054e-8-1)<1e-10
def fp(E):
    x=E/.51099895
    kn=2*pi*2.8179403e-13**2*((1+x)/x**2*(2*(1+x)/(1+2*x)-log(1+2*x)/x)+log(1+2*x)/(2*x)-(1+3*x)/(1+2*x)**2)
    return 1-kn*3.343e23/.016
xs=[]
for line in Path('data/raw/xcom.html').read_text().splitlines():
    p=re.findall(r'>([0-9.]+E[+-]\d+)<',line)
    if len(p)==8:
        e,_,_,_,n,t,tot,_=map(float,p)
        xs.append([e,(n+t)/tot,fp(e)])
        assert fp(e)<(n+t)/tot
assert len(xs)==8
np.savetxt('results/xcom.csv',xs,delimiter=',',header='MeV,XCOM_pair_fraction,model',comments='')
tab=np.loadtxt('data/efficiency.csv',delimiter=',',skiprows=1)
def f(E):
    u=(E/197.327*1.8)**2
    return 64*(1-u/8)**2*exp(-u/2)*fp(E)*.8/E
J=sum(quad(f,a,min(b,80))[0]*eff for a,b,_,_,eff in tab if a>=20)
assert abs(J-33.6332632710124)<1.e-11
print('direct J',J)
for n in (376,377):
    U=chi2.ppf(.95,2*(n+1))/2
    print(n,U,'SK nm',1e9*(1.1193261333927746e-22/(1.05*U))**(1/3))
print('sensitivity to drop in adopted photon efficiency')
for frac in (1.25,1,.5,.1):
    print(frac,'DP nm',6.37976494*frac**(1/3),'cov um',4.92783833*frac**.2)
print('product factor', (37.0638551/4.92783833)**5)
print('adjusted widths',37.0638551/4.92783833,37063.8551/64.432194525)
print('alpha=-1 table proxy')
t=np.loadtxt('data/yukawa.csv',delimiter=',',skiprows=1)
j=(t[:,0]>=.018)&(t[:,0]<=.04);t=t[j]
print('signed',np.interp(0,-np.log(-t[:,4]),t[:,0]*1.e3),'bounded delta3.84',np.interp(log(3.84),np.log((1+2*t[:,1])/t[:,2]**2),t[:,0]*1.e3))
print('37um photon cutoff in eV',6.582119569e-16*299792458/37.e-6)
