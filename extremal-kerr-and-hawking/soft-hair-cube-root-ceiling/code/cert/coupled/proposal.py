"""Exploratory log-mesh surrogate only. Uses sampled local costs, no enclosures."""
import numpy as np
from scipy.optimize import minimize
from math import pi
u=np.exp(np.arange(-20,51,.02))
du=.02*u
def G(v):
 n=2*v/(np.sqrt(1+4*v)+1);return np.log1p(n)+n*np.log1p(1/n)
def Gp(v):
 x=np.sqrt(1+4*v);return np.log1p((x+1)/(2*v))/x


np.seterr(all='ignore')
u=u[::2];du=du[::2]*2
ts=np.linspace(0,3,121)
q=np.linspace(.001,.9999,1000)
H=-np.log(q)-(1/q-1)*np.log1p(-q)
def calc(x,pr=False):
 r,h,c,p,b,y,j,d=np.exp(x)
 e=np.exp(-u/h)
 L=np.maximum(0,1-pi*u/(6*c))**2
 Z=1-p*e*L
 rs=y*d**np.arange(19);hs=j*256.**np.arange(19)
 D0=r*e/Z
 D=D0+np.sum(np.exp(-u[:,None]/hs)*rs,axis=1)
 V=1/(pi*pi*D*u**2)
 W=du*V*Gp(V)*D0/D/r/Z*e
 ki=u<c*8
 K=np.sum(W[ki,None]*np.maximum(0,1-u[ki,None]*ts*pi/(6*c))**2,axis=0)+(ts==0)*W[~ki].sum()
 ka=(W*L).sum()
 z=np.minimum((H[:,None]+q[:,None]*K).min(axis=0),np.minimum(K,2.77*.18+.82*K))
 save=(z+b*(ts-1))
 adj=save.min()-p*ka
 l=rs/4+np.sqrt((rs/4)**2+rs*pi*hs/6)
 R=(rs*(1+np.log(l/rs)+rs/(2*l)+np.log1p(pi*hs/(3*l)))).sum()+c*np.log1p(r/c)+r*np.log1p(c/r)+r*np.log1p(pi*h/(3*c))
 E=G(V)@du
 if pr: print(np.exp(x),R,E,R+E,ka,save.min(),ts[np.argmin(save)],adj,R+E-adj*r)
 return R+E-adj*r
if __name__=='__main__':
 p=np.log([.34,115,21,.36,.15,.02,22000,.072]);calc(p,True)
 for _ in range(2):
  o=minimize(calc,p,method='Nelder-Mead',options=dict(maxiter=360));calc(o.x,True);p=o.x

 print("Rounded proposal")
 calc(np.log([.342,113.5,16.25,.354,.204,.01545,72000,1/14]),True)
