"""Independent finite lift. Floats pick moves only. Every chosen update is evaluated with Arb."""
from flint import arb as R,ctx
from math import log1p,expm1,sqrt,comb
from itertools import combinations_with_replacement
from collections import Counter
import sys
ctx.prec=int(sys.argv[1])
def inv(y):
 assert 0<y<R('.39')
 e=y.expm1()
 x=(e/(1+(1-e*e).sqrt())).upper()
 assert 0<x<R('.25')
 return x
def D(x):return 2*x.log1p()-(x*x).log1p()
def turn(x,q):return inv(2*q*x.log1p()-(x**(2*q)).log1p())
def dt(x):return 2*log1p(x)-log1p(x*x)
def candidate(y):
 if y>=.38:return 1.
 z=expm1(y)
 return z/(1+sqrt(1-z*z))
def schedule():
 home=(2,(4,4,4))
 U={home:inv(R('.0543'))}
 score={home:float(U[home])}
 acts=Counter()
 # Preserve the sequence of dependencies, including all rotated auxiliaries.
 for sweep in range(12):
  changes=0
  for t in range(2,14):
   for b in combinations_with_replacement(range(4,27),3):
    key=t,b
    last=best=score.get(key,1.)
    old=t-1,b
    if old in U:
     v=score[old]**(t/(t-1))
     if v<best:best=v;choice=('time',old)
    for w in set(b):
     rest=list(b);rest.remove(w)
     rot=tuple(sorted(rest+[2*t]))
     for a in range(4,w):
      h=t,tuple(sorted(rest+[a]))
      if h not in U:continue
      x=score[h];q=w/a
      if a==2*t:
       v=candidate(2*q*log1p(x)-log1p(x**(2*q)))
       if v<best:best=v;choice=('side',h,w,a)
      aux=min(13,a),rot
      if aux in U:
       v=candidate(q*(dt(x)+log1p(score[aux]**(a/aux[0]))))
       if v<best:best=v;choice=('aux',h,w,a,aux)
    if best>=min(last*(1-1.e-13),.25):continue
    typ,h=choice[:2];x=U[h]
    if typ=='time':y=(x**(R(t)/(t-1))).upper()
    else:
     w,a=choice[2:4]; q=R(w)/a
     if typ=='side':y=turn(x,q)
     else:
      aux=choice[4]
      s=(U[aux]**(R(a)/aux[0])).upper()
      y=inv(q*(D(x)+s.log1p()))
    U[key]=y;score[key]=float(y);changes+=1;acts[typ]+=1
  print('sweep',sweep,changes)
  if not changes:break
 print('moves',acts)
 rates=[]
 for j in range(2,14):
  v=[U[j,b] for b in combinations_with_replacement(range(4,2*j+1),3)]
  assert len(v)==comb(2*j-1,3)
  r=max(v);rates.append(-r.log()/j)
  print('radius',j,len(v),int((r*10**12).ceil().unique_fmpz()))
 assert r<R('.029101350628')
 n=13
 while n<500 and r>R('1e-40'):
  q=R(n+1)/n
  for i in range(3):r=turn(r,q)
  r=(r**q).upper();n+=1
  rates.append(-r.log()/n)
 a=r;c=0
 for _ in range(3):
  c=(c+(1+a)*(1+a**2-a*a.log())/(1-a)).upper()
  a=(r*(c/n).exp()).upper();assert a<R('.25')
 g=min(rates+[rates[-1]-c/(n-1)])
 print('terminal',n,'c',c.str(22),'minimum',g.str(26))
 assert g>R('.006013444058') and g<R('.006013444059')
if __name__=='__main__':schedule()
