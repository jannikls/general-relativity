"""Full metric two-jet computation. Only FLINT integer polynomials and Python."""
from flint import fmpz_poly as Z
from itertools import product
from functools import lru_cache as memo
import json
class Rat:
 def __init__(s,a=0,b=1):
  a,b=Z(a),Z(b)
  assert b
  d=a.gcd(b)
  if b.leading_coefficient()<0:d=-d
  s.a,s.b=a//d,b//d
 def __bool__(s):return bool(s.a)
 def __neg__(s):return Rat(-s.a,s.b)
 def __add__(s,o):
  if isinstance(o,int):o=Rat(o)
  if not isinstance(o,Rat):return NotImplemented
  return Rat(s.a*o.b+s.b*o.a,s.b*o.b)
 __radd__=__add__
 def __mul__(s,o):
  if isinstance(o,int):return Rat(s.a*o,s.b)
  if not isinstance(o,Rat):return NotImplemented
  return Rat(s.a*o.a,s.b*o.b)
 __rmul__=__mul__
 def __sub__(s,o):return s+-o
 def __rsub__(s,o):return -s+o
 def __truediv__(s,o):return s*Rat(1,o) if isinstance(o,int) else s*Rat(o.b,o.a)
 def __rtruediv__(s,o):return Rat(s.b,s.a)*o
 def __pow__(s,n):return Rat(s.a**n,s.b**n)
 def diff(s):return Rat(s.a.derivative()*s.b-s.a*s.b.derivative(),s.b*s.b)
 def __repr__(s):return f'({s.a})/({s.b})'
 def pack(s):return [[int(x) for x in p.coeffs()] for p in (s.a,s.b)]
r=Rat([0,1]); f=1-2/r
def potential(n):return 2*f*(n*n*(n+1)*r**3+3*n*n*r**2+9*n*r+9)/(r**3*(n*r+3)**2)
V=potential(2); Z4=potential(9)
# Linear generators +/-k denote U_k and W_k. Arbitrary ell=4 metric jets
# are triples (field,dt,dr), kept only to linear order in those jets.
class J(dict):
 def __init__(s,v=0):
  if isinstance(v,dict):super().__init__((k,c) for k,c in v.items() if c)
  else:super().__init__({():(Rat(v) if type(v)==int else v)} if v else {})
 def __neg__(s):return J({m:-c for m,c in s.items()})
 def __add__(s,o):
  d=dict(s)
  for k,c in J(o).items():d[k]=d.get(k,0)+c
  return J(d)
 __radd__=__add__
 def __sub__(s,o):return s+-o
 def __rsub__(s,o):return -s+o
 def __mul__(s,o):
  d={}
  for k,c in s.items():
   for m,a in J(o).items():
    if k and m and (len(k)+len(m)>2 or type(k[0])==tuple or type(m[0])==tuple):continue
    z=tuple(sorted(k+m));d[z]=d.get(z,0)+a*c
  return J(d)
 __rmul__=__mul__
 def __truediv__(s,o):return s*(Rat(1)/o)
 def part(s,n):
  return J({k:c for k,c in s.items() if (2 if k and type(k[0])==tuple else len(k))==n})
 def D(s,a):
  out=J()
  for m,c in s.items():
   if a in ('u','v','r'):out+=J({m:c.diff()*{'u':-f/2,'v':f/2,'r':1}[a]})
   for j,x in enumerate(m):out+=J({m[:j]+m[j+1:]:c})*image(x,a)
  return out
def var(i):return J({(i,):Rat(1)})
p=var(0)
@memo(None)
def image(i,a):
 if type(i)==tuple:
  k,t,b=i
  assert a in ('r','t')
  return var((k,t+(a=='t'),b+(a=='r')))
 if a=='t':return image(i,'u')+image(i,'v')
 if a=='r':return (image(i,'v')-image(i,'u'))/f
 sign=1 if a=='u' else -1
 if i*sign>=0:return var(i+sign)
 z=-V*p/4
 for _ in range(abs(i)-1):z=z.D('u' if i>0 else 'v')
 return z
K=p.D('r')*f+p*(6*r**2+6*r+6)/(r**2*(2*r+3))
H=(3*p/r-K)*(2+3/r)/f+r*K.D('r')
L=r*p.D('t').D('r')+p.D('t')*(2*r**2-6*r-3)/((r-2)*(2*r+3))
A,B,C,D=[var((j,0,0)) for j in 'ABCD']
# Coordinates (t,r,z=cos(theta),q=i phi). At z=0 evaluate ordinary
# derivatives before inversion. (1-z^2)^(ell/2+delta) exp(ell q).
indices=range(4)
@memo(None)
def metric(i,j,*ds):
 if j<i:return metric(j,i,*ds)
 if i!=j and (i,j)!=(0,1):return J()
 a={(0,0):f*(-1+H+A),(1,1):(1+H+B)/f,(0,1):L+C,
    (2,2):r**2*(1+K+D),(3,3):-r**2*(1+K+D)}[i,j]
 nz=ds.count(2)
 if nz==1:return J()
 delta=[0,0,-1,1][i]
 a=sum((a.part(n)*(2*n)**ds.count(3)*(-(2*n+2*delta) if nz==2 else 1) for n in range(3)),J())
 for d in ds:
  if d<2:a=a.D('tr'[d])
 return a
diag=[-1/f,f,1/r**2,-1/r**2]
@memo(None)
def inv(i,j):
 h=lambda i,j:metric(i,j)-metric(i,j).part(0)
 return J(diag[i] if i==j else 0)+diag[i]*diag[j]*(-h(i,j)+sum(h(i,k)*diag[k]*h(k,j) for k in indices))
@memo(None)
def low(h,i,j,*ds):return (metric(h,i,j,*ds)+metric(h,j,i,*ds)-metric(i,j,h,*ds))/2
@memo(None)
def G(k,i,j):return sum(inv(k,h)*low(h,i,j) for h in indices)
def dG(k,i,j,b):
 return sum(inv(k,h)*(low(h,i,j,b)-sum(metric(h,w,b)*G(w,i,j) for w in indices)) for h in indices)
@memo(None)
def ric(i,j):
 return sum(dG(k,i,j,k)-dG(k,i,k,j)+sum(G(k,k,b)*G(b,i,j)-G(k,j,b)*G(b,i,k) for b in indices) for k in indices)
def calc():
 for i in indices:
  for j in range(i,4):
   assert not ric(i,j).part(0) and not ric(i,j).part(1),(i,j,ric(i,j).part(1))
 print('PASS ten vacuum components orders 0,1')
 # Y44 tracefree Hessian at equator is diag(6,6) in (z,q).
 P=(ric(2,2)-ric(3,3))/(2*r**2);N=(ric(2,2)+ric(3,3))/12
 terms=[ric(0,0),ric(1,1),ric(1,3)/4,P,N,P.D('r')]
 master=r/10*(D+f*(B-r*D.D('r'))/(9+3/r))
 E=f*(f*master.D('r')).D('r')-master.D('t').D('t')-Z4*master
 # Eliminate every independent off-shell jet, no source projector input.
 cols=terms+[E]
 keys=sorted(k for k in set().union(*cols) if k and type(k[0])==tuple)
 rows=[[a.get(k,Rat()) for a in cols] for k in keys]
 for i in range(6):
  j=next(j for j in range(i,len(rows)) if rows[j][i])
  rows[i],rows[j]=rows[j],rows[i]
  rows[i]=[x/rows[i][i] for x in rows[i]]
  for j,row in enumerate(rows):
   if j!=i:rows[j]=[x-row[i]*y for x,y in zip(row,rows[i])]
 proj=[row[-1] for row in rows[:6]]
 print('projector tt rr rA P N P_r',proj)
 S=E-sum(c*t for c,t in zip(proj,terms))
 assert S and all(len(k)==2 for k in S)
 print('PASS arbitrary ell4 metric eliminated',len(keys),'jets. S terms',len(S))
 return S
def regularizer():
 # Published candidate, checked directly from the raw metric.
 u,v,b,d=map(var,[1,-1,2,-2])
 return (11*p*p/(12*r)-43*p*(u-v)/(105*r)+(1/(21*r)-r/30)*p*(b+d)
 +2*r*(u*u+v*v)/45+(r**2/90-r/270)*(u*b-v*d)
 -(2869/(735*r)+232/(105*(r-2)))*u*v
 +(208/(315*r)+r**2/45+32/(105*(r-2)))*(u*d-b*v)
 +(200/(441*r)+r**3/90+16/(105*(r-2)))*b*d)
def scale(c,m):
 def rev(a):return Z([int(u)*2**i for i,u in enumerate(a.coeffs())][::-1])
 yp=c.b.degree()-c.a.degree()+sum(1-i for i in m if i<0)-2
 return Rat(rev(c.a)*Z([0,1])**max(0,yp),rev(c.b)*Z([0,1])**max(0,-yp)*Z([1,-1]))
if __name__=='__main__':
 S=calc();Q=regularizer(); LQ=-4*Q.D('u').D('v')-Z4*Q
 assert not (Q.D('u').D('v')-Q.D('v').D('u'))
 T=S-LQ
 assert len(T)==len(S)==24 and set(T)==set(S)
 out={}
 for name,X in [('raw',S),('Q',Q),('LQ',LQ),('regular',T),('scaled',{m:scale(v,m) for m,v in T.items()})]:
  out[name]=[[*m,*c.pack()] for m,c in sorted(X.items())]
 for m,c in sorted(T.items()):
  assert c.a(2)==0 and c.b(2)!=0
  z=scale(c,m); assert z.b(0)*z.b(1)!=0 and all(t>=0 for t in z.b.coeffs())
  if m[0]*m[1]>=0:assert S[m].a(2)==0 and S[m].b(2)!=0
  print(m,'horizon scaled',z.a(1),'/',z.b(1))
 with open('data/coeff.json','w') as stream:json.dump(out,stream,indent=1)
 print('PASS full domain denominators, both endpoints, mixed commutation')
