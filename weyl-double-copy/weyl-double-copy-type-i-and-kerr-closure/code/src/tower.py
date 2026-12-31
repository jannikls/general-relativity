from fr import *
from itertools import combinations
import pickle
C=Ctx(('k','l','m','n','h','x','y','j','T'))
k,l,m,n,h,x,y,j,T=C.g
to=lambda nd:FR(C,*[C.c.from_dict(p) for p in nd])
table=[[to(p) for p in row] for row in pickle.load(open('table.pkl','rb'))]
op=list(zip(*table[:9]));br=table[9:]
P=4*h*(j-x)+12*(k*m-l*n)-3*(k-n)*(h+1)
E=4*(y**2-x*j)-T**4
dd=(12*l*n+4*h*x)/(3*(h+1));ee=(6*l*m+6*k*n-4*h*y)/(3*(h+1))
Q=Ctx(('k','l','m','n','h','d','e','T'))
k1,l1,m1,n1,h1,d1,e1,t1=Q.g
XX=(3*(h1+1)*d1-12*l1*n1)/(4*h1);YY=(6*l1*m1+6*k1*n1-3*(h1+1)*e1)/(4*h1)
JJ=(3*(h1+1)*(d1+k1-n1)-12*k1*m1)/(4*h1)
V=Q.g[:5]+[XX,YY,JJ,t1]
def ev(p):
 a=Q.k(0)
 for i,c in p.to_dict().items():
  z=Q.k(int(c))
  for j,q in enumerate(i):
   if q:z=z*V[j]**int(q)
  a=a+z
 return a
def sub(f):return ev(f.n)/ev(f.d)
D=[[sub(der(o,f)) for f in [k,l,m,n,h,dd,ee,T]] for o in op]
B=[[sub(f) for f in row] for row in br]
def fmt(f):return str(f.n)+' / ('+str(f.d)+')'
for i in range(8):print(i,*[fmt(o[i]) for o in D],sep='\n')
for row in B:print('br',*map(fmt,row))
E0=sub(E)
dp=[sub(der(o,P)) for o in op]
print('E',fmt(E0))
for i in dp:print('Pder',fmt(i))
qs=[E0]+dp
for a0,(i,j) in enumerate(combinations(range(4),2)):
 for z in range(8):
  f=der(D[i],D[j][z])-der(D[j],D[i][z])-sum(B[a0][u]*D[u][z] for u in range(4))
  if not f.zero():qs.append(f)
print('sizes',len(qs),[(len(f.n),f.n.total_degree()) for f in qs])
pickle.dump([[(f.n.to_dict(),f.d.to_dict()) for f in row] for row in D+[qs]+B],open('tower.pkl','wb'))
