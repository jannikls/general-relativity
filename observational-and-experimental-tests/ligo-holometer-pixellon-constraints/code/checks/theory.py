"""Linearized variation (retain lapse), Gamma-Gamma bulk, harmonic and optical controls."""
import sympy as S
import numpy as np
from scipy.special import j0
from scipy.integrate import quad
from scipy.optimize import brentq
from flint import arb as A,ctx
from pathlib import Path
import math
ctx.prec=420
vals={k:A(v) for k,v in (l.split('\t') for l in Path('evidence/arm64.tsv').read_text().splitlines() if '\t' in l)}
def reject(tag,equal):
 assert not equal,tag
 print('REJECT',tag)
# Fourier symbol, using a real wave with phase grad k_mu, derivative pairs averaged.
p,n,h,w,a,b,d=S.symbols('p n h w a b d', real=True)
def action(H,k):
 eta=S.diag(-1,1,1,1);u=eta*k
 r=(k.dot(u)*H+k*k.T*S.trace(eta*H)-k*(H*u).T-(H*u)*k.T)/2
 G=S.simplify(r-eta*S.trace(eta*r)/2)
 C=lambda i,j,l:eta[i,i]*(k[j]*H[i,l]+k[l]*H[i,j]-k[i]*H[j,l])/2
 q=range(4)
 B=S.expand(sum(eta[i,i]*(C(l,i,j)*C(j,i,l)-C(l,i,i)*C(j,l,j)) for i in q for j in q for l in q))
 contracted=S.expand(S.trace(eta*H*eta*G))
 assert S.expand(2*B+contracted)==0
 return B,G,contracted
B,G,L=action(S.diag(-2*n,-p,-p,-p),S.Matrix([-w,a,b,d]))
sq=a*a+b*b+d*d
print('lapse retained B =',B,'G00 =',G[0,0],'G0i =',G[0,1:])
assert S.expand(G[0,0]+p*sq)==0 and S.expand(B.diff(n)-2*G[0,0])==0
assert S.expand(S.trace(G[1:,1:].subs(n,0))-p*(sq-3*w*w))==0
B=B.subs(n,0);L=L.subs(n,0)
assert S.expand(B-p**2*(sq-3*w*w)/2)==0 and S.expand(L+2*B)==0
tt=action(S.diag(0,h,-h,0),S.Matrix([-w,0,0,d]))[0]
assert S.expand(tt-h*h*(w*w-d*d)/2)==0
print('EH scalar',B,'Li hG',L,'EH tensor',tt)
reject('action +2',S.expand(L-2*B)==0)
reject('trace as complete vacuum solution',G[0,0].subs({a:1,b:0,d:0,p:1,w:S.sqrt(3)/3})==0)
# analytic kernel, Eq (8), using Abel-regulated sine integral at equal time
assert S.simplify((1/(2*S.pi))/(2*S.pi**2)*S.pi/2-1/(8*S.pi**2))==0
reject('Eq 8 printed coefficient',S.Rational(1,8)==S.Rational(1,32))
for j in range(1,60):
 z=S.symbols('z')
 assert S.diff(S.legendre(j,z),z).subs(z,1)==S.Rational(j*(j+1),2)
for x in [A('0.9999999999'),A('.1'),A('-.99')]:
 total=A(0)
 for j in range(1,201):
  term=(1-x.legendre_p(j))/(j+1);assert term>0
  total+=term
 print('N=200 D/A',x,(2*total).str(14))
theta=A('.03');xx=theta.cos();ratio=2*sum((1-xx.legendre_p(i))/(i+1) for i in range(33))
print('32 D/A',ratio.str(20),'signed finite part',(-theta**2/24).str(20))
reject('signed variance',ratio.overlaps(-theta**2/24))
# disk pair E[R^2]=D^2/4, Strehl coefficient
assert S.Rational(4,384)/2/4==S.Rational(1,768)
pi=A.pi();c=A(299792458)
ell=(8*pi*A('1.054571817e-34')*A('6.67430e-11')/c**3).sqrt()
dist=A('2.2e9')*A('9.4607304725808e15')
def coeff(v):return -A(v).log()*(A('2.2e-6')/(2*pi))**2*8*pi**2/(dist*ell)
def I(f,B):
 z=2*(pi*A(B)*f/c)**2
 return z/6*(-z).hypgeom([1,1,1.5],[2,2,2,2.5])
def integ(f,B):
 U=2**.5*2*np.pi*f*float(B)/299792458
 # interchange integrations and integrate directly, stable near t=0
 def fn(t):
  y=t*t/4
  b=y*(1-y/4+y*y/36-y*y*y/576) if t<.02 else 1-j0(t)
  return b*(1/t-1/U)
 return quad(fn,0,U,epsabs=1e-14,limit=250)[0] if U else 0
for tag,B,v in [('PDS','46.6','.8'),('PDS30','30','.65')]:
 budget=coeff(v)
 print(tag,'phase budget',(-A(v).log()).str(18),'length budget',(-A(v).log()*(A('2.2e-6')/(2*pi))**2).str(18))
 cases=[('f'+str(f),0,f) for f in (2000000,8000000,15460000,17000000,36000000)]
 cases+=[(str(i)+'to'+str(j),10**6*i,10**6*j) for i,j in [(1,8),(8,40),(13,80)]]
 cases+=[('narrow'+str(f)+'_'+str(w),f-w//2,f+w//2) for f in (17000000,17600000) for w in (20000,25000)]
 for key,i,j in cases:
  k=tag+'.'+key;out=budget/(I(j,B)-I(i,B))
  num=float(budget)/(integ(j,B)-integ(i,B))
  print(k,out.str(21),'J0',num)
  assert vals[k].overlaps(out) and out.rel_accuracy_bits()>80 and abs(num/float(out)-1)<1e-10
 if tag=='PDS':
  reject('20 kHz as 0-17 MHz',vals['PDS.f17000000'].overlaps(vals['PDS.narrow17600000_20000']))
  reject('amplitude in place of squared visibility',(coeff('.64')/I(17000000,B)).overlaps(vals['PDS.f17000000']))
  for alpha in ['1','0.5','0.1','0.03','0.01']:
   root=brentq(lambda f:float(alpha)*integ(f,B)-float(budget),100,2e6)
   a=int(root*1e3)
   assert A(alpha)*I(A(a-1)/1000,B)<budget<A(alpha)*I(A(a+2)/1000,B)
   assert abs(root-float(vals['PDS.root'+alpha].mid()))<.001
   print('root',alpha,root)
# Separate giant hard cutoff check by polynomial summation via Newton differences.
# coefficient (l+k)! / [(l-k)! (k!)^2 (l+1)] polynomial of degree 2k-1.
th=A('46.6')/dist;z=(th/2).sin()**2
for exponent in (18,23,24):
 N=10**exponent;total=A(0)
 for k in range(1,40):
  seq=[math.comb(l,k)*math.comb(l+k,k) for l in range(2*k)]
  from fractions import Fraction
  seq=[Fraction(v,l+1) for l,v in enumerate(seq)]
  coef=Fraction(0)
  for m in range(2*k):
   coef+=seq[0]*math.comb(N+1,m+1)
   seq=[v-u for u,v in zip(seq,seq[1:])]
  term=z**k*coef.numerator/coef.denominator
  total+=(-1)**(k+1)*term
 r=z*(N-k)*(N+k+1)/(k+1)**2;assert r<1
 total+=A(0,term*r/(1-r))
 out=coeff('.8')/total
 assert out.overlaps(vals['PDS.N1e'+str(exponent)])
 print('Newton hard window',N,out.str(18))
