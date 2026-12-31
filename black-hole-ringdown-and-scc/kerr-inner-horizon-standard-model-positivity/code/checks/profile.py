"""Cross-check the reduced model from the two signed Frobenius currents."""
if not __debug__:raise SystemExit('assertions needed')
from sympy import symbols, I, zeros, Rational as R, prod, simplify, expand, Matrix, diff
from mpmath import mp
from flint import ctx,arb as A
import re,math
beta,h,t,y,x,u,v,b,g,d,alpha,p,xi=symbols('beta h t y x u v b g d alpha p xi', real=True)
assert Matrix([y**6,alpha*y**2+y**6/4]).jacobian([y,alpha]).det()*y**2==6*y**9
assert simplify((2*p*g*g)*xi**2-2*b**2).subs(g**2,p).subs(p,b/xi).expand()==0
for j in [1,2,4]:
 s=R(j,2)
 V=(y**6*x**2+y**6/4-(alpha*y**2+y**6/4))**2+2*j*y**6*x
 assert expand(V.subs(x,u/y**2)-y**4*((u**2-alpha)**2+2*j*u))==0
 M=zeros(j)
 for k in range(j):
  M[k,k]=beta+I*h*(k-R(j-1,2))
  if k:M[k-1,k]=k*(k-s+I*t)
  if k+1<j:M[k+1,k]=I*(k+1-j)
 F=expand(M.det())
 assert F.is_real
 weight=simplify(I*(-1)**j*t*(s-I*t)*I**j/prod(s-I*t-k for k in range(j)))
 assert simplify(weight-{1:t,2:1,4:1/(1+t**2)}[j])==0
 if j==4:assert expand(F.subs(h,0)-(beta**2-t)*(beta**2-9*t)-9)==0
 print('j',j,'det',F,'weight',weight)
 for B in [b,-b]:
  q=d+2*B*v+g*v**2
  assert expand((B+g*v)**2-g*q-t+p**2/4-(b**2-g*d-t+p**2/4))==0
  assert expand(q**2+2*j*(B+g*v)-(d+2*B*v)**2-2*j*B-g*(2*d*v**2+4*B*v**3+g*v**4+2*j*v))==0
mp.dps=125
def reflected(j,b,t,h,r):
 # No spin reversal. Solve the ODE for each signed s and extract B_s by Abel's identity.
 z=r*mp.exp(mp.j*mp.pi/4);m=j-1;s=mp.mpf(j)/2
 def sums(slow):
  a0=mp.mpc(0);a1=mp.mpc(1)
  n0=m if slow else 0
  value=z**n0;D=n0*value
  for k in range(1,(r*r-12 if slow else 920)):
   if slow:
    l=m+2-k
    a=((b+mp.j*h*(m/2-k+1))*a1+l*(l-s+mp.j*t)*a0)/(mp.j*k)
    n=m-k
   else:
    a=-((b+mp.j*h*(k-1-m/2))*a1+mp.j*(k-2-m)*a0)/(k*(k-s+mp.j*t))
    n=k
   value+=a*z**n;D+=n*a*z**n
   a0,a1=a1,a
  return value,D
 F,dF=sums(False);S,dS=sums(True)
 return (F*dS-S*dF)*z**(-s+mp.j*t)*mp.exp(mp.j*(h*z+z*z/2))/(s-mp.j*t)
for row in open('test'):
 j,k,mid,rad=re.fullmatch(r'(\d+) (-?\d+) \[(\S+) \+/- (\S+)\]\n',row).groups()
 j=int(j);b=mp.mpf(k)/2;t=-mp.mpf(3)/4;h=mp.mpf(7)/4
 results=[]
 for r in (13,14):
  n=mp.j*(-1)**j*(j/2-mp.j*t)*reflected(j,b,t,h,r)*mp.conj(reflected(-j,b,t,h,r))
  results.append(t*(n-1/(mp.exp(2*mp.pi*t)-(-1)**j)))
 delta=abs(results[-1]-mp.mpf(mid))
 print('two-current j,beta',j,b,'D',mp.nstr(results[-1],18),'R drift',mp.nstr(abs(results[1]-results[0]),5),'delta from kernel midpoint',mp.nstr(delta,5))
 assert abs(results[1]-results[0])<mp.mpf('1e-14') and delta<mp.mpf(rad)+mp.mpf('1e-16')
ctx.prec=350
K=A(160)
tail=10**10*K**4*(-K/2).exp()/(1-16*A(-80).exp())
factor=lambda n:math.factorial(n)*4**(n+1)
moment=262*700**6+192*(500**6*(factor(0)+factor(1))+64*(factor(9)+factor(10)))
match=2*(tail+10**15*A(-96900).exp())+4*A(moment)/10**31
print('moment',moment,'shell',tail.str(16),'match',match.str(16))
assert match<A('3.641e-11') and 1000*A('42.4').exp()<10**23
for n,claim in [(1,194200872),(3,193525004)]:
 v=A(195353728-814921-n*337934)/10**9-(2+n)*A('1e-10')
 print('N',n,'guaranteed floor',v.str(14))
 assert v> A(claim)/10**9
print('REDUCED PASS')
