"""Independent curvature calculation, sequence acceleration and moment tests."""
from fractions import Fraction as Q
import math, re, json, hashlib
from pathlib import Path
from mpmath import mp
mp.dps=175
cert=Path('../cert/records')
def bounds(s):
 a,b,d=map(int,re.fullmatch(r'\[(-?\d+),(-?\d+)\]e-(\d+)',s).groups())
 return Q(a,10**d),Q(b,10**d)
def record(name):
 return {a:bounds(b) for a,b in (s.split() for s in (cert/(name+'.tsv')).read_text().splitlines())}
def real(q):return mp.mpf(q.numerator)/q.denominator
def reject(tag,ok):
 if ok:raise AssertionError('escaped: '+tag)
 print('REJECT',tag)
def extrap(x,m,n):
 # annihilates 1/m, 1/(m(m-1)), ... through n terms.
 return mp.fsum((-1)**i*math.comb(n,i)*math.comb(m-i,n)*x[m-i] for i in range(n+1))
def sine_series(N,ell):
 # y_j is v^(-2j) in the log-free perturbation. Use (1+a^2/v^2)^2
 # to turn the Volterra series into a four-level banded recurrence.
 z=[mp.zero]*(N+6)
 def a2(v):
  w=[(v[j-1]+2*v[j]+v[j+1])/4 for j in range(len(v)-1)]+[mp.zero]
  w[0]+=(v[0]-v[-1])/4
  return w
 def rhs(j):
  prev=y[j-1]
  p=a2(prev)
  multD=lambda v:[x*d for x,d in zip(v,D)]
  dp=a2(multD(prev))
  dpp=a2(a2(multD(y.get(j-2,z))))
  pp=a2(y.get(j-2,z))
  ppp=a2(a2(y.get(j-3,z)))
  d=2*j-2
  out=[8*p[i]-d*(d+1)*prev[i]-2*dp[i]-dpp[i]-2*(d-2)*(d-1)*pp[i]-(d-4)*(d-3)*ppp[i] for i in range(j+1)]
  if j==1:out[0]-=8
  if j==2:out[0]+=20*ell-6;out[1]-=2
  if j==3:out[0]+=3*ell;out[1]+=ell
  return out
 D=[1-(2*i+1)**2 for i in range(len(z))]
 y={0:z.copy()};y[0][0]=mp.mpf(4)/3
 seq=[]
 for j in range(1,N+1):
  r=rhs(j)
  if abs(r[0])>mp.mpf('1e-140')*(1+max(map(abs,r))):raise ValueError('incompatible slow row at '+str(j))
  y[j]=z.copy()
  for i in range(1,j+1):y[j][i]=r[i]/D[i]
  if j>=2:y[j][0]=rhs(j+1)[0]/(2*j*(2*j+1)-6)
  seq.append(-y[j][1]*8**j/math.factorial(2*j-1))
  y.pop(j-3,None)
 return seq
def sine():
 import sympy as sy
 v,x=sy.symbols('v x');k=sy.sqrt(8)
 d=v*v+x*x
 p=4*x**3-3*x;B=-2*x**5+3*x**3-3*x/4
 y=p+(B-2*v*p/k)/d
 def adj(y):return sy.cancel(sy.diff(y,v,2)+2*k*sy.diff(y,v)+(9-8*v*v*x*x/d**2)*y+(1-x*x)*sy.diff(y,x,2)-x*sy.diff(y,x))
 assert adj(y)==0
 reject('wrong Jost correction sign',adj(y-2*B/d)==0)
 # Exterior Laurent residue directly, dropping one total derivative.
 E=lambda j:Q(math.comb(2*j,j),4**j)
 def factor(j):return Q(-16*(-1)**j*(j+1)*8**(j+1),math.factorial(2*j+3))
 A=sum(factor(j)*(-2*E(j+3)+3*E(j+2)-Q(3,4)*E(j+1)) for j in range(70))
 err=12*abs(factor(70))
 lo,hi=record('sine')['Kmu']
 assert lo<A-err<A+err<hi
 ans=real(A)
 # Independent quadrature of the angular mean with no power expansion
 def val(t):
  a=mp.cos(t);h=mp.sqrt(8)*a
  return (16*a**4-24*a**2+6)*(mp.sinc(h)-mp.cos(h))
 avg=2/mp.pi*mp.quad(val,[0,mp.pi/2])
 assert abs(ans-avg)<mp.mpf('1e-150')
 print('sine Kmu',mp.nstr(avg,107),'rigorous Laurent tail <',mp.nstr(real(err),4))
 try:sine_series(4,mp.mpf(1)/2)
 except ValueError as exc:assert 'at 2' in str(exc);print('REJECT curvature log 1/2 at inverse degree four')
 else:raise AssertionError()
 series=sine_series(240,mp.mpf(2)/5)
 for j in (20,40,60):
  a=extrap(series,239,j)
  print('sine recurrence order',j,'difference',mp.nstr(a-ans,6))
  assert abs(a-ans)<mp.mpf('1e-29')
def moments():
 # Coefficient check via two different routes. Tail handled analytically in the text.
 eta=Q(4,5);d=Q(3,4)
 assert 8+3-2*math.isqrt(24*10**100)*Q(1,10**50)>0
 assert (11-d/eta**2)**2>96 and 11>d/eta**2
 reject('eta=3/4 at n=3',(11-d/Q(3,4)**2)**2>96)
 for n in (0,1,3,4,9,40,41,97):
  C=4-n*n
  a,b=Q(0),Q(1,C);bound=Q(1,3)
  for j in range(1100):
   assert abs(b)<=bound*(j+1)
   a,b=b,(3*b-d*a)/C;bound*=eta
 # Exact synthetic remainder through the cutoff, with a nonzero infinite tail.
 P=880
 for n in (0,1,3,7):
  C=4-n*n
  J=lambda j:Q(1,j+1)+(-1)**j*Q(2,j+3)
  X=lambda j:J(j)+Q((7*j)%17-8,10**6) if j<P else Q(0)
  U=lambda j:C*J(j)-3*J(j+1)+d*J(j+2)
  ubar=(abs(C)+3+d)*Q(3,P+1)
  z=ubar/(1-eta);w=z/(1-eta)
  for j in reversed(range(P)):
   r=abs(U(j)-C*X(j)+3*X(j+1)-d*X(j+2))
   z=r+eta*z;w=z+eta*w
   assert abs(X(j)-J(j))<=w/3
 # A complement-only input with error located at cutoff forces a genuine tail.
 reject('zero residual beyond cutoff',abs(J(P))<=0)
 # Manufactured resonant + complementary Volterra coupling, scalar two-mode blocks.
 # U_p=A/(p+1) plus a known long-factor term. Use a manufactured inhomogeneity.
 m=Q(7,6)
 for j in range(20):
  t=Q(1,j+1);c=Q(-1,j+3);s=Q(1,j+2);b=Q(-1,j+4);w=m/(j+1)
  F=-3*t+d*s-w*b
  G=3*c-3*b+d*Q(-1,j+5)-w*t
  T=(d*s-F-w*b)/3
  C=(G+w*T+3*b-d*Q(-1,j+5))/3
  assert (T,C)==(t,c)
  assert C-w*T/3!=c and (d*s+F+w*b)/3!=t
 print('moment inverse 8 rows x 1100, 4 exact infinite-tail tests x 880, 20 resonant updates')
 print('REJECT omitted resonant restoration and reversed target sign')
 for law,B in [('displayed',1),('shifted',mp.mpf('1.5'))]:
  data=record(law)
  h,q,m=[real(data[t+'.prefix_plus_tail'][1]) for t in 'HQM']
  a=mp.sqrt(3)/2
  G=a*h*h;F=B*G+(a*h*q+a*h*G)/2
  J=4*F/(3*P-4*a*m);U=(F+a*m*J)/(P+1)
  assert 4*a*m<3*P and data['Lipschitz'][1]<Q(829,1000) and data['self.radius_ratio'][1]<Q(829,1000)
  assert abs(J-real(data['high_abs_moment'][1]))<mp.mpf('1e-11')
  assert abs(U-real(data['high_forcing_moment'][1]))<mp.mpf('1e-11')
  print(law,'J*, U* from rounded input majorants',mp.nstr(J,12),mp.nstr(U,12))
def quartic():
 for i,law in enumerate(['displayed','shifted']):
  low,high=map(real,record(law)['K2'])
  for N,cut,bits in [(640,28,960),(1080,42,1472)]:
   lines=Path(f'conformal-{N}-{cut}-{i}-{bits}.txt').read_text().splitlines()
   A,B,C=map(mp.mpf,lines[0].split()[1:])
   b=mp.mpf(1)+mp.mpf(i)/2;c=mp.mpf('0.5')-i
   lam=5*b*b/6+3*c/4
   assert max(abs(lam*A*A-2),abs(B*lam-b),abs(3*C+B))<mp.mpf('1e-105')
   reject(law+' static omitted '+str(N),abs((b*C+3*c*A*A/4)-2)<mp.mpf('1e-100'))
   x=[mp.mpf(s.split()[1]) for s in lines[1:]]
   assert len(x)==N//2
   for r in ([34,46] if N==640 else [45,60]):
    y=extrap(x,len(x)-1,r)
    print(law,N,cut,bits,r,mp.nstr(y,62))
    if N==640:assert abs(y-low)<mp.mpf('1e-29')
    else:assert low<y<high
   reject(law+' pole used as K '+str(N),low<y/2<high)
if __name__=='__main__':sine();moments();quartic()
