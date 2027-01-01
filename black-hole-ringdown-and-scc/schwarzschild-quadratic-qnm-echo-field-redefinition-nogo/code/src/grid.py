"""Generate spectral elements with exact-in-degree integration (including highest mode).
The input profile is the specified tapered, degree-45 fit from the reference."""
import numpy as np,json,sys
from flint import arb as B, acb as C, ctx,fmpq,arb_series as Series
ctx.prec=620;ctx.cap=3
rows=json.load(open('data/coeff.json'))['scaled']
pr=np.load('scratch/qnm220.npz')
def poly(a,y):
 t=0
 for v in reversed(a):t=t*y+v
 return t
def initial(y,f,x):
 t=2*y-1; a=C(0);b=C(0)
 for k in range(len(pr['c'])-1,0,-1):a,b=C(complex(pr['c'][k]))+2*t*a-b,a
 g=C(complex(pr['c'][0]))+t*a-b
 step=1 if x is None else 1/(1+(-4*x/3).exp())
 return step*g*(-4*C(0,1)*C(complex(pr['w']))*f.log()).exp()
def V(n,y):
 return (8*n*n*(n+1)+12*n*n*y+18*n*y*y+9*y**3)/(4*(2*n+3*y)**2)
def matrix(n):
 x=[-B.cos_pi_fmpq(fmpq(j,n)) for j in range(n+1)]
 c=[(-1)**i*(2 if i in (0,n) else 1) for i in range(n+1)]
 for i,y in enumerate(x):
  d=[c[i]/(c[j]*(y-v)) if j!=i else B(0) for j,v in enumerate(x)];d[i]=-sum(d)
  def T(k,t):return (2*t*T(k-1,t)-T(k-2,t)) if k>1 else (t if k else B(1))
  def integ(k,t):
   if k==0:return t
   if k==1:return t*t/2
   return T(k+1,t)/(2*k+2)-T(k-1,t)/(2*k-2)
  h=[(integ(k,y)-integ(k,x[0]))*2/n/abs(c[k]) for k in range(n+1)]
  u=[sum(h[k]*(-1)**k*B.cos_pi_fmpq(fmpq(j*k,n)) for k in range(n+1))/abs(c[j]) for j in range(n+1)]
  assert sum(u).overlaps(y+1)
  yield y,d,u
def write(n,spacing,path,powers):
 with open(path,'w') as stream:
  def put(*vals):print(*(B(v).mid().str(176,radius=False) for v in vals),file=stream)
  T=list(matrix(n))
  print(n,len(powers),file=stream)
  for _,d,u in T:put(*d,*u)
  for i,j,_,_ in rows:print(i+3,j+3,file=stream)
  for k in powers:
   eps=B(10)**(-k);left=2*(1+eps+eps.log());right=5+2*B('1.5').log()
   m=int(np.ceil(float((right-left)/spacing)));step=(right-left)/m
   outer=list(map(B,['.4','.22','.11','.05','.02','0']))
   sections=[(left+h*step,left+(h+1)*step,0) for h in range(m)]+[(a,b,1) for a,b in zip(outer,outer[1:])]
   print(k,len(sections),float(-2*left),file=stream)
   for a,b,typ in sections:
    for t,_,_ in T:
     ell=(b-a)/2; v=(a+b)/2+ell*t
     if typ:
      y=v if abs(v)>B('1e-100') else B(0); f=1-y; x=2/y+2*(f/y).log() if not y.is_zero() else None
      wf=-f/(4*ell);jac=-ell
     else:
      x=v;w=(x/2-1).exp().lambertw();f=w/(1+w);y=1/(1+w)
      wf=1/(2*y*y*ell);jac=y*y*f*ell/2
     h=initial(y,f,x)
     Y=Series([y,1]);q=Y**2*(1-Y);pot=V(2,Y)*q
     vx=-pot.derivative()/2;vxx=-(vx*q).derivative()/2
     put(wf,y,-f/4,jac*V(2,y),jac*V(9,y),jac*vx[0]/2,jac*vxx[0]/4,h.real,h.imag,
          *(jac*poly(A,y)/poly(D,y) for _,_,A,D in rows))
   print('grid',n,k,len(sections),flush=True)
if __name__=='__main__':write(14,3.5,'data/flat.txt',[10,20,40])
