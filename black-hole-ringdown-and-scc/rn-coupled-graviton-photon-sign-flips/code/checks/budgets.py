"""Second implementation. Separate interval geometry, tighter integrals, different mesh.
No input balls from the package. Run with python-flint."""
from flint import acb, arb as A, ctx
from functools import lru_cache
import sys
ctx.prec=192
pi=A.pi()
cases={'0.93':(34,6,4),'0.96':(28,5,4),'0.992':(18,5,1),
       '0.93843404816':(32,13,8),'0.93843404825':(32,13,8),
       '0.98780448535':(22,7,2),'0.98780448544':(22,7,2),
       '0.96502052040':(26,9,4),'0.96502052049':(26,9,4)}
def begin(Q,l):
 if Q=='0.992':return [None,0,2,3,3,5][l]
 if len(Q)<7:return l
 return [-12,-2,0,3][l] if l<4 else min(l+1,10)
def hull(a,b):return A(a).union(b)
def sq(x):return x*x
def ex(x):return x.exp()
def bose(w):return (1-ex(-2*x*w))*(1-ex(-2*z*w))
def mom(a,w):return (1+a*w)*ex(-a*w)/(a*a)
def series(val,rate):
 ratio=ex(-rate)*(1+1/lam)**3
 assert ratio<1
 return val/(1-ratio)
@lru_cache(None)
def ellipse(y,n):
 Y=A(y); W=(Y*Y-d*d).sqrt()
 out=[]
 for k in range(n):
  t=pi*hull(k,k+1)/n
  c,s=t.cos(),t.sin()
  r=acb(1+Y*c,W*s); D=acb(W*c,Y*s)
  out.append((1/r,1/(r*r),d*d/(4*D*D),(r*r/D)**2))
 return out
def bounds(l,t,angular=False):
 global lam
 lam=A(l)+A('0.5')
 L=l*(l+1)
 b=3+(2*t-3)*(9+4*q*(L-2)).sqrt() if t else A(-2)
 H=(4 if t else -2)*q
 big=3+(4*q*lam*lam+9*d*d).sqrt()
 if not angular:
  # Ascending coefficients of numerator about r=p. Count derivative sign variations.
  u=[0,2*d,A(1)]; v=[L*p*p-b*p+H,2*L*p-b,A(L)]
  pol=[sum((u[i]*v[j] for i in range(3) for j in range(3) if i+j==k),A(0)) for k in range(5)]+[A(0)]
  co=[(k-6)*pol[k]+p*(k+1)*pol[k+1] for k in range(5)]
  sig=[1 if a>0 else -1 if a<0 else 0 for a in co if a!=0]
  assert 0 not in sig and sig[0]==1 and sig[-1]==-1 and sig==sorted(sig,reverse=True)
 s2=1/(lam*lam)
 if angular:
  # include the scalar via b+2=H+2q=0
  b1=hull(-big,2+big)*s2
  b2=hull(0,6*q)*s2
  b3=hull(0,s2)
 else:b1,b2,b3=(b+2)*s2,(H+2*q)*s2,s2
 @lru_cache(None)
 def coeff(y,n):
  return [(1-b1*u+b2*v-b3*j,g) for u,v,j,g in ellipse(y,n)]
 def logbound(y,n,lo,hi,inv=False):
  # return circuit log K and growth I in the specified scaling
  band=hull(lo,hi); power=band**2
  last=None; jumps=A(1); integ=A(0)
  for c,g in coeff(y,n):
   h=c*power-g if inv else c-power*g
   # Only the choice of norm is approximate
   a=A(max(0.004,float(abs(h.mid())))**0.5)
   if last is not None:
    jumps*=last/a if last>a else a/last
   last=a
   integ+=abs(h-a*a).upper()/a
  return jumps.upper(),(pi*integ/n).upper()
 def column(w):
  # Unscaled for finite modes. Use twice as many cells per unit u.
  y=A(1); v=A(0); rate=A(0)
  for G,inv in realpath:
   A0=G.lower()
   if angular:
    pot=1-s2*(A('0.25')+big*inv+2*q*inv**2)
   else:pot=L-b*inv+H*inv**2
   B0=(pot/G-w*w*G).lower()
   if not B0>0:continue
   k=(A0*B0).sqrt()/128
   K=lam*k if angular else k
   sh,ch=K.sinh(),K.cosh()
   if angular:rate+=k*K.tanh()
   y,v=ch*y+sh*(A0/B0).sqrt()*v,ch*v+sh*(B0/A0).sqrt()*y
  assert v>0
  return v,rate
 def lower(w,start=A(0)):
  # exact polynomial integration after discarding thermal exponential
  c,r=column(w/lam if angular else w)
  if angular:c*=lam
  J,I=logbound('1.65' if angular else '2.7',512 if angular else 256,0,w/lam)
  a,h=1/(2*x),1/(2*z)
  def poly(w):return w**4/4+(a+h)*w**3/3+a*h*w*w/2
  integ=(poly(w)-poly(start))*ex(-S*start)
  cost=32*integ*(1+J*ex(lam*I))/(c*c)
  return series(2*lam*cost,2*r-I) if angular else cost
 def upper(F):
  val=A(0)
  for k in range(100 if angular else 20):
   if angular:
    y=next(y for lim,y in [(7,'1.05'),(17,'1.07'),(34,'1.15'),(62,'1.22'),(84,'1.38'),(100,'1.5')] if k<lim)
    n=1792 if k<17 else 640
    step=A(1)/25
   else:y='2.45';n=320;step=lam/(20*F)
   a,e=k*step,(k+1)*step
   J,I=logbound(y,n,a,e,True)
   rate=S-I
   assert rate>0,(Q,l,t,k,rate)
   w=lam/e
   part=2*(1+J)*mom(rate,w)/bose(w)
   val+=series(2*lam*part,rate/e) if angular else part
  return val
 def middle():
  val=A(0)
  for k in range(10,25 if angular else 38):
   r=A(1)/(100 if angular else 150)
   a,e=k*r,(k+1)*r
   J,I=logbound('1.65' if angular else '1.78',512 if angular else 192,a,e)
   rate=a*S-I
   val0=(1+J)*ex(-lam*rate)*(e*e-a*a)*lam*lam/bose(a*lam)
   if not angular and k<23:
    test=16*sq(e*lam/column(e*lam)[0])
    if test<1:val0*=test
   val+=series(2*lam*val0,rate) if angular else val0
  return val
 if angular:
  pref=1/(2*sq(pi*m))
  u=lower(lam/10);v=middle();w=upper(None)
  theta=A('1.4'); F=1000*d/m**2+200*lam
  r=m*(theta/2).cos()
  J=(1/m-1/p)*theta/theta.sin()*(lam*lam+big/r+4*q/(r*r))
  UV=pref*l*l*(sq(J/(2*F)*ex(J/F))*mom(2*theta*m*m/d,F)+mom(2*z,F)/(1-ex(-2*z*F)))
  print('angular',Q,l,*[str((pref*a).upper().str(12)) for a in [u,v,w,u+v+w]],'UV',UV.str(12),flush=True)
  return
 N,end,F=cases[Q]
 weight=(2*l+1)/((4 if t else 8)*sq(pi*m))
 if l>end:
  j=99; a=lower(lam/15)+middle();u=upper(38*lam/150)
 else:
  j=begin(Q,l);w=A(2)**(j-10);u=upper(A(F))
  splits=4 if j>=9 else 1
  a=sum(lower(w*(k+1)/splits,w*k/splits) for k in range(splits))
 print('edge',Q,l,t,j,(weight*a).str(12),(weight*u).str(12),flush=True)
 return (a+u)*weight
if __name__=='__main__':
 Q=sys.argv[1]
 q=sq(A(Q));d=(1-q).sqrt();p=1+d;m=1-d;x=pi*p*p/d;z=pi*m*m/d;S=x+z
 realpath=[]
 for i in range(1,2101):
  u=hull(i,i+1)/128
  r=1+d*u.cosh()
  realpath.append((r*r/(d*u.sinh()),1/r))
 bounds(int(sys.argv[2]),1,True)
 if Q in cases:
  total=A(0)
  for l in range(0 if Q.startswith('0.965') else 1,cases[Q][0]):
   for t in ([0] if Q.startswith('0.965') else [1] if l==1 else [1,2]):
    total+=bounds(l,t)
  print('edges',Q,total.str(14))
