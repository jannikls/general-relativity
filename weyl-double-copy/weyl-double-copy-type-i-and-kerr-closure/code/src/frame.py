from fr import *
from itertools import product,combinations
names=('m','t','v','a','b','g','j','s')+tuple(f'H{i}{k}' for i,k in combinations(range(5),2))+tuple(f'K{i}{k}' for i,k in combinations(range(5),2))
F=Ctx(names)
m,t,v,a,b,g,j,s=F.g[:8]
# r=s eta ; x=t eta ; ds=0, dt=v eta. eta=diag(1,1)
O=F.k(0);I=F.k(1);eta=[I,O,O,I];A=[a,b,g,j]
R=range(4); pairs=list(combinations(R,2))
from itertools import combinations_with_replacement
sy=list(combinations_with_replacement(R,2))
H={(i,l):F.g[8+q] for q,(i,l) in enumerate(sy)}
K={(i,l):F.g[18+q] for q,(i,l) in enumerate(sy)}
H.update({(l,i):H[i,l] for i,l in pairs}); K.update({(l,i):K[i,l] for i,l in pairs})
H0=(m+1)/6
f=12*m*t/(m-1)
L=s/2-6*t/(m-1)
C=((m+1)*(m*m+14*m+1)*s*s-48*(m*m-10*m+1)*s*t-720*(m+1)*t*t)/(18*(m-1)**4)
# product coefficient check 12*(m²+26m+1)-60*(m²-14/5m+1) = -48*(m²-10m+1)
def fmt(x):return str(x.n)+' / ('+str(x.d)+')'
def act(G,u,l):return G[u][l]
def gam(i):
 z=i%2
 u,w=eta[z],eta[2+z]
 r=s*u; y=s*w
 J=a if z==0 else b; B=g if z==0 else j
 data=[r+5*J,B,t*u+H0*(r+6*J)/2,t*w+H0*(y+6*B)/2,m*J,m*(y+5*B)][i//2:][:5]
 d=(data[0]-L*eta[i]-3*A[i])/4
 e=(data[3]-3*H0*data[1])/(m-9*H0**2)
 h=data[1]-3*H0*e
 return [[d,e],[h,-d]]
Gam=[gam(i) for i in R]
for G in Gam:print('Gamma',*[fmt(x) for row in G for x in row])
def full(i,r,k):
 u,z=divmod(r,2);l,q=divmod(k,2)
 return (Gam[i][u][l] if z==q else O)+(H[i,2*q+z]-Gam[i][q][z] if u==l else O)
W=[[[full(i,r,k) for k in R] for r in R] for i in R]
U=[[f*eta[i],v*eta[i],None]+[K[i,r]-sum(W[i][r][k]*A[k] for k in R) for r in R]+[None] for i in R]
eq=[]
for i in R:eq.append(H[i,0]+H[i,3]-L*eta[i]-3*A[i]+der(U[i],C)/C)
psi=[I,O,H0,O,m]
def curve(i,j,u,w):
 x,y=Gam[i],Gam[j]
 r=i//2+j//2+u
 target=(psi[r] if w==1 else -psi[r+1])*(j%2-i%2)*C
 return der(U[i],y[u][w])-der(U[j],x[u][w])+sum(x[u][l]*y[l][w]-y[u][l]*x[l][w] for l in range(2))+sum((W[i][j][l]-W[j][i][l])*Gam[l][u][w] for l in R)-target
eq+=[curve(i,j,u,w) for i,j in pairs for u,w in [(0,0),(0,1),(1,0)]]
def elim(eq,cols):
 eq=eq[:];piv={}
 for k in cols:
  rows=[q for q in eq if not q.diff(k).zero()]
  if not rows:continue
  t=min(rows,key=lambda q:len(q.n))
  eq.remove(t)
  print("pivot",k,fmt(t.diff(k)))
  r=t/t.diff(k)
  piv={j:q-q.diff(k)*r for j,q in piv.items()}|{k:r}
  eq=[q-q.diff(k)*r for q in eq]
  eq=[q for q in eq if not q.zero()]
 return eq,piv
rem,piv=elim(eq,list(range(18,28))+list(range(8,18)))
print('piv',list(piv),'rem',len(rem))
for z in rem:print(len(z.n),fmt(z)[:290])
target=(m+1)**3*s**3-54*(m-1)**2*t*s**2-(1080*m+432)*t*t*s+4320*t**3+54*(m-1)**2*v*s
assert (rem[0]**2-(target/(18*(m-1)**2*((m+1)*s+12*t)))**2).zero()
assert (rem[0]+rem[1]).zero()
