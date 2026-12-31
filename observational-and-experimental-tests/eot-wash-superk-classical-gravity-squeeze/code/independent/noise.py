"""Generate all six lower limits without importing upstream code."""
from pathlib import Path
import numpy as np
from math import sqrt,pi,comb,erfc,exp,factorial
from scipy.special import roots_legendre,gammainccinv
from scipy.optimize import brentq
import re
G=6.67430e-11
c=299792458.
h=1.054571817e-34
h_eV=6.582119569e-16
A=3*h**2/4/(4*pi)**1.5
D=h*G/(4*sqrt(pi))
# Two-dimensional cube integral in polar coordinates with diagonal symmetry
def cube(n):
 x,w=roots_legendre(n)
 angle=(x+1)*pi/8
 a=.046;L=.376
 top=a/np.cos(angle)
 radius=(x[:,None]+1)*top/2
 def d(z):return np.hypot(radius,z)
 kernel=2*(d(a)-radius)+2*d(L)-d(L+a)-d(L-a)
 value=radius*(a-radius*np.sin(angle))*(a-radius*np.cos(angle))*kernel
 I=np.sum(w[:,None]*w*value*top/2)/8
 yl=(1.74e-15*a**3/(8*pi*G))**2/(I-2e-14*a**3)
 print('LPF',n,I,yl,1/(4*yl))
 return 1/(4*yl)
U=cube(96);assert abs(cube(48)/U-1)<1e-12
def modes(omega):
 dt=12*pi*pi*omega*(67900/3.085677581491367e22/(2*pi*25))**3
 return dt,.75*(4*pi*G)**2/(dt*c**3)
C=.75*(4*pi*G)**2/(3.3e-67*c**3)
print('A D Dt raw x raw rounded-x',A,D,*modes(1e-9),C)
PX=.75*(h/1.66053906660e-27)**2*.0037
# Integrate angular Klein-Nishina differential cross section, using log(E/E').
def pair(E):
 k=E/.51099895
 x,w=roots_legendre(40)
 high=np.log1p(2*k)
 y=(x[:,None]+1)*high/2
 r=np.exp(-y)
 cost=1-np.expm1(y)/k
 # dOmega=2*pi*dy/(k*r)
 sigma=pi*2.8179403e-13**2*high/(2*k)*np.sum(w[:,None]*r*(r+1/r-1+cost**2),axis=0)
 return 1-sigma*3.343e23/.016
source=Path('.')
content=(source/'data/raw/xcom.html').read_text()
vals=np.array(re.findall('>([0-9.]+E[+-][0-9]+)<',content),float).reshape(-1,8)
xp=(vals[:,4]+vals[:,5])/vals[:,6]
kn=pair(vals[:,0])
print('XCOM',xp,'integrated KN',kn)
assert (xp>kn).all() and np.allclose(np.c_[vals[:,0],xp,kn],np.loadtxt(source/'results/xcom.csv',delimiter=',',skiprows=1),rtol=0,atol=2e-14)
N0=22.5e9/18.01528*6.02214e23*1497*86400
K=G*(1.602176634e-19)**2/(12*pi**2.5*8.8541878128e-12*c**3)
e,w=roots_legendre(64)
E=[];power=[]
for lo,hi,_,_,eff in np.loadtxt('.work/efficiency'):
 if lo<20:continue
 a,b=np.log(lo),np.log(min(hi,80))
 E.extend(np.exp((a+b)/2+e*(b-a)/2));power.extend(eff*w*(b-a)/2)
E=np.array(E)
u=(E*1.80/197.327)**2
power=64*.8*np.array(power)*pair(E)*(1-u/8)**2*np.exp(-u/2)
J=sum(power);Y=J*N0*K
print('oxygen.seconds K J Y PX',N0,K,J,Y,PX)
assert abs(J-33.6332632710124)<1e-11
angles=np.loadtxt('.work/angles')
print('20-38,38-50,50-78,78-90',np.histogram(angles[:,2],bins=[20,38,50,78,90],weights=angles[:,3])[0])
upper=float(Path('.work/upper').read_text())
def solve(coeff,limit,n,slope=0,spectrum=False):
 # log nm, so absolute accuracy is comparable across scales
 def remaining(y):
  r=1e-9*np.exp(y)
  keep=np.sum(power/(1+(E*1e6*r/h_eV/c)**2))/J if spectrum else 1/(1+(slope*r)**2)
  return np.log(keep*coeff/(limit*r**n))
 return np.exp(brentq(remaining,-12,14,xtol=1.e-14))
for N in [int(angles[:,3]@angles[:,4]),int(sum(angles[:,3])),378,343]:
 ul=gammainccinv(N+1,.05)
 cap=D*ul*1.05/Y
 print('N U padded Psk',N,ul,ul*1.05,cap)
 for m,n,spec in [('DP',3,D),('ultra',5,A*U),('cov',5,A*C)]:
  r=solve(spec,cap,n); x=solve(spec,PX,n)
  sk=solve(spec,cap,n,spectrum=True)
  envelope=solve(spec,cap,n,20e6/h_eV/c)
  xr=solve(spec,PX,n,140000/h_eV/c)
  heat=solve(spec,1e-11,n,1e14/c)
  print(m,'white Xwhite SKintegrated SKenvelope Xcut heat [nm]',r,x,sk,envelope,xr,heat)
  assert sk<envelope<max(xr,heat)
  if N in [376,377]:
   ref=next(line.split(',') for line in (source/'results/lower.csv').read_text().splitlines() if line.startswith(f'{N},{m},'))
   np.testing.assert_allclose([r,x,max(xr,heat)],np.array(ref[2:],float),rtol=2e-13,atol=0)
 print('ratios',upper*1000/r,upper*1000/heat,'fifth power',(upper*1000/r)**5)
 if N!=377:continue
 for f in [1.25,1,.5,.1]:
  print('eff factor, DP nm, cov um',f,solve(D,cap/f,3),solve(A*C,cap/f,5)/1000)
 print("transverse lower white um, tied nm",solve(A*C*8/9,cap,5)/1000,solve(A*C*8/9,1e-11,5,1e14/c))
 for omega in (1e-9,3.2e-10,7.5e-10,2.6e-10):
  dt,xc=modes(omega)
  print('LVK sensitivity (unrounded)',omega,dt,'white um, cutoff nm, ratio',solve(A*xc,cap,5)/1000,solve(A*xc,1e-11,5,1e14/c),upper*1000/solve(A*xc,cap,5))
 for scale in [.1,1,10]:
  print('heat multiplier, endpoint nm',scale,solve(A*C,1e-11*scale,5,1e14/c))
 print('white thresholds [rad/s]',c/(r*1e-9),80e6/h_eV,'factor',80e6*r*1e-9/(c*h_eV))
 print('DP convention rescaling Angstrom',.54/(8*pi)**(1/3))
print('radial block, finite k, real tail, Gauss tail, Cauchy (SK)')
bounds=[4.001*21200*2.00001**41/factorial(41),800*1e13*exp(104)/(93*comb(92,46)**2*2**92),30*40000*400*exp(-800*.0535)/(.0535*800**2),30*40000*.05433*.09862*sqrt(pi)/(.037*2)*erfc(220*.037),120*100*1e-32/.9]
print(bounds)
assert all(x<y for x,y in zip(bounds,[3e-32,1.6e-22,4e-15,1e-22,2e-28]))
