"""Refinement of the direct field scheme using complex128 for speed."""
from grid import write
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
import os
def run(path,dt,inspect=None):
 with open(path) as f:
  n,sets=map(int,f.readline().split());n+=1
  M=np.array([list(map(float,f.readline().split())) for _ in range(n)])
  D=M[:,:n];I=M[:,n:]
  pairs=np.array([list(map(int,f.readline().split())) for _ in range(24)])
  for _ in range(sets):
   power,m,delay=map(float,f.readline().split());m=int(m)
   mat=np.array([list(map(float,f.readline().split())) for _ in range(m*n)]).reshape(m,n,-1)
   wf,y,b,v,l,d,e,a,c=mat.transpose(2,0,1)[:9]
   assert np.allclose(l/v, ((8*81*10+12*81*y+162*y*y+9*y**3)/(4*(18+3*y)**2))/((96+48*y+36*y*y+9*y**3)/(4*(4+3*y)**2)))
   def integ(t,init):
    h=-t@I.T;return h+np.r_[init,init+np.cumsum(h[:-1,-1])][:,None]
   def rhs(A):
    p,h=A;w1=wf*(p@D.T);w2=wf*y*(w1@D.T)+2*b*w1;w3=wf*y*(w2@D.T)+3*b*w2
    for w in (w1,w2,w3):w[:-1,-1]=w[1:,0]
    u1=integ(v*p,(w1*y**2)[0,0]);u2=integ(v*u1-d*p,(w2*y**3)[0,0]);u3=integ(v*u2-2*d*u1+e*p,(w3*y**4-2*d*wf*y**2*p)[0,0])
    J=[w3,w2,w1,p,u1,u2,u3];t=sum(mat[:,:,j+9]*J[u]*J[o] for j,(u,o) in enumerate(pairs))
    wh=wf*y*y*(h@D.T);wh[:-1,-1]=wh[1:,0]
    g=integ(l*h+t,wh[0,0])
    hh=g+(u1**2+p*u2)*11/60+u1*u2/540-(3*u1*u2+p*u3)*2/45-(u2**2+u1*u3)/810+u1**2/180
    return np.array([u1+y*y*w1,g+wh]),np.array([j[-1,-1] for j in (u1,hh)])
   A=np.array([a+1j*c,0*a+0j]);o=[]
   for k in range(int((delay+54)/dt)):
    k1,t=rhs(A);o.append(t);k2=rhs(A+dt*k1/2)[0];k3=rhs(A+dt*k2/2)[0];k4=rhs(A+dt*k3)[0];A+=dt/6*(k1+2*k2+2*k3+k4)
   if inspect is not None:inspect(np.array(o).T,int((delay-8)/dt)+1,power)
   def peak(w):
    w=w[int((delay-8)/dt)+1:];j=abs(w).argmax()
    assert 0<j<len(w)-1 and np.isfinite(w).all()
    g=CubicSpline(np.arange(len(w)),w)
    return -minimize_scalar(lambda t:-abs(g(t)),bounds=(j-1,j+1),method='bounded').fun
   P,H=map(peak,np.array(o).T);H*=.5331090465573078
   print('order',n-1,'dt',dt,'eps',power,'peaks',P,H,'Rhat',abs(.3736716844180418-.0889623156889357j)*H/(2*P**2),flush=True)
if __name__=='__main__':
 run('data/flat.txt',1/16)
 write(18,3.,'scratch/fine.txt',[10,20,40])
 run('scratch/fine.txt',1/32)
