# The coordinate functions L and Lbar drop out of the frame brackets.
from fr import *
from itertools import product,combinations
C=Ctx(('A','B','s','t','Q')); A,B,s,t,Q=C.g
O=C.k(0); I=C.k(1); H=Q/(A*B)
# A=r+L_w B=r+Lbar_z s=L_ww t=Lbar_zz Q=kappa |q|^2 exp(z+w)/4
e=[[I,I,O,O,O],[-H,-H,O,O,O],[O,t/B,O,t/B,Q/B],[s/A,O,s/A,O,Q/A]]
def d(i,f):return der(e[i],f)
N=range(4); pairs=list(combinations(N,2))
br={(i,j,k):O for i,j,k in product(N,repeat=3)}
def setb(i,j,k,v):br[i,j,k]=v;br[j,i,k]=-v
setb(0,1,0,-d(0,H))
setb(0,2,2,-1/B);setb(0,3,3,-1/A)
setb(1,2,0,d(2,H));setb(1,2,2,H/B)
setb(1,3,0,d(3,H));setb(1,3,3,H/A)
setb(2,3,1,(A-B)/(A*B));setb(2,3,0,(A-B)*H/(A*B))
sig=[-1,-1,1,1]
c=lambda i,j,k:br[i,j,k^1]*sig[k]
G={(i,j,k):sig[k]*(c(i,j,k^1)-c(j,k^1,i)+c(k^1,i,j))/2 for i,j,k in product(N,repeat=3)}
def R(i,j,k,l):
 # g(e_i,R(e_k,e_l)e_j)
 h=i^1
 return sig[i]*(d(k,G[l,j,h])-d(l,G[k,j,h])+sum(G[l,j,u]*G[k,u,h]-G[k,j,u]*G[l,u,h]-br[k,l,u]*G[u,j,h] for u in N))
Riem={(i,j,k,l):R(i,j,k,l) for i,j in pairs for k,l in pairs}
for (i,j,k,l),f in Riem.items():
 assert (f-Riem[k,l,i,j]).zero()
 assert f.zero() or divmod(f.n,Q.n)[1]==0
def fmt(x):return str(x.n)+' / ('+str(x.d)+')'
Ric={(j,l):sum(sig[i]*R(i^1,j,i,l) for i in N) for j,l in product(N,repeat=2)}
print('curvature entries',len(Riem),'all vanish at Q=0')
for k,f in Ric.items():
 if not f.zero(): print('Ric',k,fmt(f))
assert sum(sig[i]*Ric[i,i^1] for i in N).zero()
g=lambda i,j:sig[i] if j==i^1 else 0
def W(i,j,k,l):
 return R(i,j,k,l)-(g(i,k)*Ric[j,l]-g(j,k)*Ric[i,l]-g(i,l)*Ric[j,k]+g(j,l)*Ric[i,k])/2
p=[W(*v) for v in [(0,2,0,2),(0,1,0,2),(0,2,3,1),(0,1,3,1),(1,3,1,3)]]
for i,f in enumerate(p):print('Psi',i,fmt(f))
print('test',fmt(3*p[2]*p[4]-2*p[3]**2))
x=s/A; y=t/B; v=x-1
assert all((f-h).zero() for f,h in zip(p,[O,O,2*Q/(A**3*B),(-2+3*x)*Q/(A**3*B),(1-4*x+3*x*x)*Q/(A**3*B)]))
assert (3*p[2]*p[4]-2*p[3]**2+2*Q**2/(A**6*B**2)).zero()
xi=-v/2
assert (p[4]+4*xi*p[3]+6*xi**2*p[2]).zero()
# F is divided by q exp(w). Fbar likewise omits its conjugate factor.
def form(A,v):
 f={(0,1):1/A**2,(2,3):-1/A**2,(1,3):-v/A**2}
 return lambda i,j:f.get((i,j),O)-f.get((j,i),O)
F=form(A,v); fb=form(B,y-1); sw=[0,1,3,2]
for i,j in product(N,repeat=2):
 T=2*Q*sum(sig[k]*F(i,k)*fb(sw[j],sw[k^1]) for k in N)
 assert (T-Ric[i,j]).zero()
for i,j,k in combinations(N,3):
 E=sum(d(a,F(b,c))+(F(b,c)/A if a==3 else O)-sum(br[a,b,h]*F(h,c) for h in N) for a,b,c in [(i,j,k),(j,k,i),(k,i,j)])
 print(i,j,k,fmt(E))
 assert E.zero()
print('Einstein Maxwell, alignment and strict type II passed')
