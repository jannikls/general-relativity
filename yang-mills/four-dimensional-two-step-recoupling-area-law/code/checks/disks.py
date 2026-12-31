"""Independent finite disk cumulants using longer expansion and Weyl weight projection."""
from independent import R,ctx,defaultdict,err,rd,lru_cache,fac,out,re
from collections import Counter
import itertools
@lru_cache(None)
def terms(g):
 if g==2:steps=((1,0),(-1,0))
 else:steps=((1,0),(0,1),(-1,-1),(-1,0),(0,-1),(1,1))
 # Unrestricted walk exponential and full Weyl density for arbitrary Laurent polynomials
 w={(0,0):1}
 def con(p,q):
  a=defaultdict(int)
  for (i,j),x in p.items():
   for (k,l),y in q.items():a[i+k,j+l]+=x*y
  return a
 if g==2:w=con(w,{(0,0):2,(-2,0):-1,(2,0):-1})
 else:
  for (a,b),(c,d) in itertools.combinations(steps[:3],2):
   w=con(w,{(0,0):2,(a-c,b-d):-1,(c-a,d-b):-1})
 coeff=defaultdict(list)
 for n in range(90):
  for (i,j),v in w.items():
   if abs(i)<=24 and abs(j)<=24:coeff[i,j].append((n,v))
  w=con(w,Counter(steps))
 return coeff
def run(g,x,targets):
 b=R(x)/10**6
 tail=2*b**90/fac(90)
 c=terms(g)
 w=[(b/(2 if g==2 else 6))**i/(fac(i)*fac(g)) for i in range(90)]
 @lru_cache(None)
 def moment(i,j):return sum(v*w[n] for n,v in c[i,j])+err(tail)
 C=moment(0,0)
 def avg(p):return sum(x*moment(i,j) for (i,j),x in p.items())/C
 h=defaultdict(int)
 t=b.exp()/C-1
 rest=t;m=R(0);low=R(0)
 for n in range(1,20):
  for q in (range(n+1) if g==3 else [0]):
   if g==2:chi=Counter((k,0) for k in range(-n,n+1,2))
   else:
    chi=Counter()
    for i in range(q,n+1):
     for j in range(q+1):
      for k in range(j,i+1):
       r=n+q-i-j
       chi[k-r,i+j-k-r]+=1
   dim=sum(chi.values())
   u=avg(chi)/dim
   rest-=dim**2*u
   if n<=7:
    low+=dim**2*u
    for key,v in chi.items():h[key]+=v*dim*u**5
   elif u>m:m=u.upper()
   else:m=max(m,u.upper())
 # All representations beyond 19 have dimension >=21
 H=sum(h.values())
 eps=(t-low)*max(m,rest/441)**4
 M=[];p={(0,0):1}
 for j in range(1,4):
  a=defaultdict(int)
  for (k,l),v in p.items():
   for (i,y),z in h.items():a[k+i,l+y]+=v*z
  p=a
  M.append(avg(p)+err(j*eps*(H+eps)**(j-1)))
 m1,m2,m3=M
 vals=[t,m1,m2,m2-m1*m1,m3-3*m1*m2+2*m1**3]
 for v,(lo,hi) in zip(vals,zip(targets[::2],targets[1::2])):
  assert lo<v*10**12<hi,(g,x,out(v),lo,hi)
 print(g,x,out(vals[-2]),out(vals[-1]))
rows=re.findall(r'^pages (.*)',rd('A/logs/nodeA.pages'),re.M)[:12]
assert len(rows)==12
for row in rows:
 g,x,*a=map(int,row.split());run(g,x,a)
print('PASS',ctx.prec)
