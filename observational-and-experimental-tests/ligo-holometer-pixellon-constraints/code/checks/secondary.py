"""Secondary optical, spectral and diagnostic scales from independent equations."""
import math
from pathlib import Path
import numpy as np
from scipy.special import j0, roots_legendre
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from flint import arb
from sympy import symbols,integrate,expand
v={k:arb(m) for k,m in (l.split('\t') for l in Path('evidence/arm64.tsv').read_text().splitlines() if '\t' in l)}
r,u=symbols('r u')
d=(r-u)**2;g=r**2+u**2
for t in [(g-d)/2,9*(d**2-g**2)/120-(g-d)*((1-r)**2+(1-u)**2)/4]:print('K term',integrate(expand(t),(r,0,1),(u,0,1)))
pi=np.pi;c=299792458.;hb=1.054571817e-34;G=6.67430e-11
lp=np.sqrt(8*pi*hb*G/c**3)
ly=c*365.25*86400
wave=c/230e9;p=(.8/1.2)**2/(1-(.7/2.4)**2)
def S(a,w):return -np.log(a)*(w/(2*pi))**2
for key,B,D,bud in [('HSTproxy',2.4,7.9,(8e-7)**2),('HSTannulus',.8,12.8,S(((.65-p)/(1-p))**2,869e-9)),('HSTz4',2.4,12.1,(8e-7)**2),('3C279',wave*1.5e6,5.4,S((6510/8800)**2,wave)),('3C273',100,2,2.4*(2.2e-6/(2*pi))**2)]:
 for f in (2_000_000,8_000_000,15_460_000,17_000_000,36_000_000):
  U=2**.5*2*pi*f*B/c
  I=quad(lambda x:(1-j0(x))*(1/x-1/U),0,U,epsabs=1e-13,limit=800)[0]
  y=bud*8*pi**2/(D*1e9*ly*lp*I)
  assert arb(str(y),str(y*1e-9)).overlaps(v[key+'.f'+str(f)]),(key,f,y)
  print(key,f,y)
print('bath 17 MHz',hb*(2*pi*np.sqrt(3)*17e6/c)**3/(36*pi**3*lp*c),'critical',3*(68000/3.0856775814913673e22)**2/(8*pi*G))
print('peak reference scales',np.sqrt(np.array([lp,lp/np.sqrt(8*pi)])/(8*pi*pi*c)))
# Gauss integration across difference and sum radii, triangular domain r>=u.
q,w=roots_legendre(144);r=(1+q[:,None])*.5;u=r*(1+q)*.5
weights=w[:,None]*w*r/2
def shape(x):
 a=np.sqrt(3)*x/pi
 return np.sqrt(12)*np.sum(weights*np.cos(x*(1-r))*np.cos(x*(1-u))*(np.sinc(a*(r-u))-np.sinc(a*np.hypot(r,u))))
for j in (0,1):
 fun=lambda t:shape(t)*t**2/(t**2+j)
 a=minimize_scalar(lambda t:-fun(t),bounds=(1,2.2),method='bounded',options={'xatol':1e-12})
 print('local peak',j,a.x,-a.fun,'integral to x=60',quad(fun,0,60,epsabs=1e-9)[0]/(4*pi**2))
q,w=roots_legendre(44);r=(1+q[:,None])*.5;u=r*(1+q)*.5
weights=w[:,None]*w*r/2
L=1.83
def T(f):return L**2*lp*shape(f*2*pi*L/c)/(8*pi*pi*c)
print('QUEST proxy',(3.e-20)**2/max(T(i*1e6) for i in range(13,81)))
for grid in [400,1000,4000]:
 x=np.linspace(1e6,2e8,grid)
 t=9/(2*(x[1]-x[0])*sum((T(f)/4e-38)**2 for f in x))
 print('QUEST grid',grid,t/.36/86400,t/.01/31560000)
