import csv,math,sys,runpy
import numpy as np
from pathlib import Path
grids={(2,4):[(0,10000,20),(10000,26000,64)],(3,4):[(0,40000,32),(40000,60000,40)],
       (1,4):[(0,8000,32),(8000,13000,40)],(2,5):[(0,14000,28),(14000,16000,16),(16000,16600,24),(16600,20000,34)]}
def phi(x):
 if x<=0:return np.nan
 r=.02745
 t=2*np.log1p(r)-np.log1p(r*r)
 if x>t:return -np.log(r)-3.57-(x-t)
 w=np.expm1(x);return -np.log(w/(1+np.sqrt(1-w*w)))-3.57
def analyze(tag,dest=None):
 from contextlib import nullcontext
 raw={}
 for row in csv.reader(open('data/'+tag+'.csv')):
  N,d,L,t,b,r=map(int,row[:6]);p,q,v=map(float,row[9:])
  assert -1<=p<=1 and -1<=q<=1 and ((p+q)/2)**2<=v+1e-10 and v<=1+1e-10
  raw[N,d,L,t,b,r]=(p+q)/2
 def get(N,d,L,t,b):return np.array([raw[N,d,L,t,b,r] if b else 0 for r in range(8)])
 def deriv(N,d,b):
  return np.array([d*(d-1)*(L//2)*L**(d-1)*(get(N,d,L,L//2,b)-get(N,d,L,L,b)) for L in (2,4)])
 def se(v):return v.std(ddof=1)/np.sqrt(len(v))
 def stats(v):
  x,y=v;z=x-y
  a,b=x.mean(),y.mean()
  hot=z[1::2].mean()-z[::2].mean()
  return [a,se(x),b,se(y),z.mean(),se(z),hot,phi(a),phi(b),phi(b)-phi(a),b/a,phi(b)/phi(a),np.exp(z.mean()),np.exp(z.mean())*se(z)]
 with (open('data/'+tag+'.summary','w') if dest is None else nullcontext(dest)) as f:
  w=csv.writer(f);w.writerow('N d beta D1 se1 D2 se2 delta seDelta hotMinusCold phi1 phi2 dPhi D2byD1 phi2byPhi1 purityRatio seRatio trapezoidDelta replicate1 replicate2 replicate3 replicate4 replicate5 replicate6 replicate7 replicate8'.split())
  for (N,d),panels in grids.items():
   v=0;trap=0
   for lo,hi,n in panels:
    h=(hi-lo)//n
    for b in range(lo+2*h,hi+1,2*h):
     x,y,z=[deriv(N,d,k) for k in (b-2*h,b-h,b)]
     v=v+h*(x+4*y+z)/30000;trap=trap+h*(x+2*y+z)/20000
     if b<panels[0][1]:continue
     a=stats(v);w.writerow([N,d,b/1e4]+[f'{s:.10g}' for s in a+[(trap[0]-trap[1]).mean(),*(v[0]-v[1])]])
     if (b-lo)%(4*h)==0 or b==panels[0][1]:print(N,d,'%.4f'%(b/1e4),' '.join('%.3f'%s for s in a[:7]),'trap %.3f'%(trap[0]-trap[1]).mean())
if __name__=='__main__':analyze(sys.argv[1])
