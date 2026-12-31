"""Small exact independent checks. No floating point or remote calls."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial as f
from itertools import product
from collections import Counter
import re
def racah(n,j,k):
 def a(x):return Q(f(n-x)*f(x)**2,f(n+x+1))
 return a(j)*a(k)*sum(Q((-1)**z*f(z+1),f(z-n-j)**2*f(z-n-k)**2*f(2*n-z)*f(n+j+k-z)**2) for z in range(n+max(j,k),min(2*n,n+j+k)+1))
seen={}
for v in Path('data/chains.rat').read_text().splitlines():
 n,j,k,a,b,c=v.split()
 n,j,k=map(int,(n,j,k))
 assert Q(a)==racah(n,j,k)==(-1)**(n+j+k)*Q(b)
 assert Q(c)==(n+1)*Q(b) and abs(Q(c))<=1
 seen[n,j,k]=Q(a)
assert len(seen)==90
for n in range(1,6):
 for i,j in product(range(n+1),repeat=2):
  assert sum((2*k+1)*seen[n,i,k]*seen[n,j,k] for k in range(n+1))==Q(i==j,2*i+1)
print('90 rational 6j values and weighted orthogonality OK')
# Enumerate the kernel of the face boundary using independent row reduction.
def rank(x):
 rows=[[a%3 for a in v] for v in x]
 k=0
 for j in range(len(rows[0])):
  i=next((i for i in range(k,len(rows)) if rows[i][j]),None)
  if i is None:continue
  rows[k],rows[i]=rows[i],rows[k]
  u=[a*rows[k][j]%3 for a in rows[k]]
  rows[k]=u
  for i in range(len(rows)):
   if i!=k:rows[i]=[(a-rows[i][j]*b)%3 for a,b in zip(rows[i],u)]
  k+=1
 return k
A=[[0]*24 for _ in range(27)]
for w,(a,b) in enumerate([(0,1),(0,2),(1,2)]):
 for x in range(8):
  j=w*8+x
  for e,v,s in [(a,x,1),(b,x^(1<<a),1),(a,x^(1<<b),-1),(b,x,-1)]:A[8*e+v][j]+=s
  A[24+w][j]=int(x&((1<<a)|(1<<b))==0)
assert rank(A[:24])==14 and rank(A)==17
G=list(product(range(3),repeat=3))
def add(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
for seed in range(13):
 a={x:((i*i+seed*i+seed**2)%29-14) for i,x in enumerate(G)}
 b=Counter()
 for i,j in product(G,repeat=2):b[add(i,j)]+=a[i]*a[j]
 r=[]
 for m in G:
  c=Counter()
  for x,v in a.items():c[sum(i*j for i,j in zip(m,x))%3]+=v
  X,Y=c[0]-c[2],c[1]-c[2]
  r.append(X*X-X*Y+Y*Y)
 assert sum(r)==27*sum(x*x for x in a.values())
 assert sum(x*x for x in r)==27*sum(x*x for x in b.values())
assert sum(x*x for x in r)*27>sum(r)**2
print('boundary rank 14, augmented rank 17, 13 signed exact order-three character tests OK')
print('squaring just the second moment fails on last test',sum(r)**2,'<',27*sum(x*x for x in r))
for name in ['su2','refined']:
 s=Path('logs/nodeA.'+name).read_text().split(' 512\n')[0]
 tag='cell 2 ' if name=='su2' else 'add '
 rows=[]
 for line in s.splitlines():
  if line.startswith(tag):
   x,y,z=map(int,line[len(tag):].split())
   if z>54300000000:break
   rows.append((x,y,z))
 def ok(v):
  return all(l<h and 0<=z<=54300000000 for l,h,z in v) and all(t[1]==u[0] for t,u in zip(v,v[1:]))
 assert ok(rows)
 i=len(rows)//2
 assert not ok(rows[:i]+rows[i+1:])
 assert not ok(rows+rows[-1:])
 assert not ok(rows[:-1]+[(*rows[-1][:2],54300000001)])
 print(name,'gap, duplication and ceiling mutations rejected')
