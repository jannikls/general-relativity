"""One prescribed return, with an explicit phase convention. Run beside the companion td.py."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline,make_interp_spline
from scipy.signal import fftconvolve
import sys
n=int(sys.argv[1]);law=sys.argv[2];eps=10.**(-n)
def delay(e):return -4*(1+e+np.log(e))
step=.04
if law=='record':
 from td import run
 r,_=run(eps,0,0,delay(eps)+160,dt=step,every=1,data={'xt':0,'wt':1.5})
 np.save('incident.npy',r)
 print('incident',n,len(r),np.max(abs(r[:,5])),np.max(abs(r[:,6])))
 sys.exit()
t=np.arange(-5000,5001)*step
w=np.load('incident.npy')
s=CubicSpline(w[:,0].real-delay(1e-40),w[:,5:7],extrapolate=False)
a=np.nan_to_num(s(t))
if law.startswith('thermal'):
 beta=4*np.pi
 kernel=beta/(np.pi*(beta**2+t**2))
 # linear convolution with the analytic whole-line Poisson kernel
 tt=np.arange(-10000,10001)*step
 kernel=beta/(np.pi*(beta**2+tt**2))
 a=fftconvolve(a,kernel[:,None],axes=0,mode='same')*step
elif law=='dir':a=-a
else:assert law=='neu'
# Smooth startup, varied as a truncation check.
lo=-150 if law=='thermal2' else -100
a*=np.clip((t-lo)/15,0,1)[:,None]**3*(10-15*np.clip((t-lo)/15,0,1)[:,None]+6*np.clip((t-lo)/15,0,1)[:,None]**2)
bc=make_interp_spline(t,a,k=5)
U=np.arange(0,100-lo+1,step/2)+lo
in2,in4=bc(U).T;d2=bc(U,1)[:,0];dd2=bc(U,2)[:,0]
# R2=R4=0 for subsequent incident waves. Supply prescribed U1 and
# d_t U1,d_t^2 U1 when differentiating at the wall.
src=Path('td.py').read_text().split('if __name__')[0]
changes=[
 ('def rhs(st):','def rhs(st,k):'),
 ('R2*W1[0,0]','in2[k]'),
 ('u20=R2*','u20=d2[k]+R2*'),
 ('U3I,e=iI','u30=dd2[k]+q[0,0]*a2[0,0]*(in2[k]+W1[0,0])/4+q[0,0]*(a2[0,0]*in2[k]-.5*a2x[0,0]*psI[0,0])/4\n        U3I,e=iI'),
 ('out=(.5*(1+R2)*ph[0,0],dphn,dp,.5*(1+R4)*cp[0,0]','out=(in2[k]+ph[0,0]/2,dphn,dp,in4[k]+cp[0,0]/2'),
 ('rhs(st)','rhs(st,2*n)'),
 ('rhs(ax(st,k1,dt/2))','rhs(ax(st,k1,dt/2),2*n+1)'),
 ('rhs(ax(st,k2,dt/2))','rhs(ax(st,k2,dt/2),2*n+1)'),
 ('rhs(ax(st,k3,dt))','rhs(ax(st,k3,dt),2*n+2)')]
for old,new in changes:
 assert src.count(old)==1,old
 src=src.replace(old,new)
exec(src)
rec,_=run(eps,0,0,100-lo,dt=step,every=2,data={'xt':0,'wt':1.5,'A':0})
u,p,h=strain44(rec)
t0=np.linspace(-8,75,12000)
def peak(x):return max(abs(make_interp_spline(u+lo,x,k=5)(t0,1)))
P=peak(p);H=peak(h)
print(n,law,'start',lo,'wall',max(abs(in2)),max(abs(in4)),'peak22',P,'peak44',H,'Rhat',abs(.373671684418-.088962315689j)*H/(2*P**2))
