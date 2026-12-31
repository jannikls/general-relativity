import flint,pickle
import sympy as sp
from itertools import product,combinations_with_replacement
from fr import *
N=Ctx(('k','q','a','b','g','j','U','V','W','Y','Z')+tuple(f'r{i}' for i in range(25)))
def get(file):
 return [FR(N,N.c.from_dict(u),N.c.from_dict(v)) for u,v in pickle.load(open(file,'rb'))]
all0=get('jet.pkl');eq=all0[:-44];OP=[all0[-44:][i*11:i*11+11] for i in range(4)]
r=get('rem.pkl');Q=r[0]
print('Q',len(Q.n),Q.d)
k,q,a,b,g,j=N.g[:6]
def special(z):
 def ev(p):
  d={}
  for ix,c in p.to_dict().items():
   i=list(ix)
   if i[3] or i[4]:continue
   i[2]+=i[5];i[5]=0
   i=tuple(i);d[i]=d.get(i,0)+int(c)
  return N.c.from_dict(d)
 return FR(N,ev(z.n),ev(z.d))
C=[special(z) for o in OP for z in [o[3],o[4],o[2]-o[5]]]
C+=[special(OP[0][2]-OP[3][2]),special(OP[1][2]),special(OP[2][2])]
C=[z for z in C if not z.zero()]
def elim(C):
 sol={}
 for i in range(6,11):
  L=[z for z in C if not z.diff(i).zero()]
  if not L:continue
  z=min(L,key=lambda z:len(z.n));print('pivot',i,z.diff(i).n,'/',z.diff(i).d)
  z=z/z.diff(i)
  C=[f-f.diff(i)*z for f in C]
  sol={u:y-y.diff(i)*z for u,y in sol.items()}|{i:z}
 return [x for x in C if not x.zero()],sol
R,M=elim(C)
print('remaining',[(len(z.n),str(z.n)[:150]) for z in R])
def plug(z):
 for i,t in M.items():
  F=z.diff(i).diff(i)/2
  z=z-F*N.g[i]**2+F*(N.g[i]-t)**2
  z=z-z.diff(i)*t
 return z
cur=9*k**3-18*k*k*q+5*k*q*q-9*k+12*q
base=[OP[0][0],OP[0][1]]
rate=plug(special(OP[0][2]))
def detect(y):
 F0=FR(N,y,N.one)
 assert all(all(not i for i in ix[2:]) for ix in y.to_dict())
 common=y.gcd(der(base,F0).n)
 print('curve',len(y),str(y)[:90],'common',str(common)[:145])
 assert common==N.one or any((common==x.n or common==-x.n) for x in [cur,q,k,k-1,k+1,k-q])
def check(p):
 for y,z in facs(p):
  if not y.derivative(1):continue
  detect(y)
qr=min(R,key=lambda z:len(z.n))
print('rate denominators',[(str(y),z) for y,z in facs(rate.d)])
print('qr',[(str(y)[:65],z) for y,z in facs(qr.n)])
for y,z in facs(qr.n):
 if y.derivative(2):
  r0=der(base+[rate],FR(N,y,N.one))
  G=y.resultant(r0.n,2)
  assert len(G)
  check(G)
 else:detect(y)
def repl(f,w):
 def ev(p):
  acc=N.k(0)
  for ix,c in p.to_dict().items():
   i=list(ix);r=i[2];i[2]=0
   acc=acc+FR(N,N.c.from_dict({tuple(i):int(c)}),N.one)*w**int(r)
  return acc
 return ev(f.n)/ev(f.d)
for y,z in facs(rate.d):
 if not y.derivative(2):continue
 w=a-FR(N,y,y.derivative(2))
 print('singular',w.n,w.d)
 rest,p=elim([repl(f,w) for f in C+[special(OP[0][2])-der(base,w)]])
 assert rest
 num=min(rest,key=lambda z:len(z.n)).n
 for l in p.values():num=num*l.d
 check(num)
print('proportional-gradient branch passed')
check((2*k*q-3).n)
