exec(open('frame.py').read().split('for z in rem:')[0])
# change variables m=(k+1)/(k-1), q=(m+1+12t)/(m-1)
free=[12,14,15,16,17]
N=Ctx(('k','q','a','b','g','j','U','V','W','Y','Z')+tuple(f'r{i}' for i in range(25)))
k,q=N.g[:2]
mm=(k+1)/(k-1);tt=(q-k)/(6*(k-1))
O=N.k(0);I=N.k(1)
dk=-(k*k-1)*(q-k)/2
dq=(27*k**3-63*k*k*q+42*k*q*q-27*k-10*q**3+27*q)/18
vv=der([dk,dq],tt)
from functools import lru_cache
def sub(z,ls):
 def ev(p):
  w=ls[0].C.k(0)
  for ix,c in p.to_dict().items():
   u=ls[0].C.k(int(c))
   for j,l in enumerate(ix):
    if l:u=u*ls[j]**int(l)
   w=w+u
  return w
 return ev(z.n)/ev(z.d)
ls=[mm,tt,vv]+N.g[2:6]+[I]+[O]*20
for i,y in enumerate(free):ls[y]=N.g[6+i]
assert all(sub(z,ls).zero() for z in rem)
for y,p0 in piv.items():ls[y]=-sub(p0,ls)
assert all(sub(z,ls).zero() for z in eq)
print('all first block rows backsubstituted',flush=True)
AA=[sub(z,ls) for z in A]
BB=[[[sub(z,ls) for z in line] for line in row] for row in W]
GG=[[[sub(z,ls) for z in line] for line in row] for row in Gam]
PP=[[[BB[i][y][z]-(GG[i][0][0] if z==y else O) for z in range(2)] for y in range(2)] for i in R]
OP=[[dk*(i in [0,3]),dq*(i in [0,3])]+[sub(z,ls) for z in U[i][3:7]]+N.g[11+5*i:16+5*i] for i in R]
for l in OP:
 print('op',[(len(z.n),str(z.d)[:90]) for z in l[:6]])
def cm(i,j,z):
 return der(OP[i],OP[j][z])-der(OP[j],OP[i][z])+sum((BB[i][j][l]-BB[j][i][l])*OP[l][z] for l in R)
def prim(i,j,u,w):
 x,y=PP[i],PP[j]
 r=i%2+j%2+u
 target=(N.g[31+r] if w==1 else -N.g[32+r])*(j//2-i//2)
 return der(OP[i],y[u][w])-der(OP[j],x[u][w])+sum(x[u][l]*y[l][w]-y[u][l]*x[l][w] for l in range(2))+sum((BB[i][j][l]-BB[j][i][l])*PP[l][u][w] for l in R)-target
eq2=[cm(i,j,u) for i,j in pairs for u in range(6)]+[prim(i,j,u,w) for i,j in pairs for u,w in product(range(2),repeat=2)]
eq2=[z for z in eq2 if not z.zero()]
print('second rows',len(eq2))
import pickle
def save(ls,name):pickle.dump([(u.n.to_dict(),u.d.to_dict()) for u in ls],open(name,'wb'))
save(eq2+[z for row in OP for z in row],'jet.pkl')
# use only constant pivots
def step(eq,cols):
 eq=eq[:];piv={}
 for k in cols:
  rows=[q for q in eq if not q.diff(k).zero() and all(all(not i for i in ix[2:]) for ix in q.diff(k).n.to_dict())]
  if not rows:continue
  t=min(rows,key=lambda q:len(q.n))
  eq.remove(t)
  r=t/t.diff(k)
  print('pivot',k,fmt(t.diff(k))[:150])
  piv[k]=r
  eq=[q-q.diff(k)*r for q in eq]
  eq=[q for q in eq if not q.zero()]
 return eq,piv
rem2,piv2=step(eq2,list(range(31,36))+list(range(11,31)))
print('piv2',list(piv2),'rem2',len(rem2))
for z in rem2:print(len(z.n),z.n.degrees()[:11],max(sum(ix[6:]) for ix in z.n.to_dict()),[i for i in range(11,31) if not z.diff(i).zero()])
save(rem2,'rem.pkl')
save([BB[i][j][h]-BB[j][i][h] for i,j in pairs for h in R],'br.pkl')
