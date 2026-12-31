"""Exact sparse integer Weyl products. Arb only after contractions. No fitted inputs to error bounds."""
from flint import ctx,arb
from decimal import Decimal
import sys,json,time,platform,flint
ctx.prec=int(sys.argv[1]); n=int(sys.argv[2]); assert n in (2,3) and ctx.prec in (256,512)
start=time.monotonic()
print(platform.node(),flint.__version__,ctx.prec,'SU',n,flush=True)
tag=sys.argv[3] if len(sys.argv)>3 else 'su'
f=json.load(open(f'data/{tag}{n}.json'),parse_float=Decimal)
c=json.load(open(f'data/{tag}core{n}.json'))
K=f['K']; B=c['B']; T=10**15
assert f['n']==n
pi=arb.pi(); q=2*pi/n; s=arb(2) if n==2 else arb(3).sqrt()
R=[arb(str(x)) for x in f['r']]
J=len(R)-1
assert R[0]==0 and all(a<b for a,b in zip(R,R[1:]))
def sparse(v,k,eps,scale):
 assert len(v)==(2*k+1)**2
 a={}
 for j,z in enumerate(v):
  i,l=divmod(j,2*k+1);i-=k;l-=k
  assert z==eps*v[-1-j] and z*scale==int(z*scale)
  if z:
   assert i%n or l%n
   a[i,l]=int(z*scale)
 return a
P=[]
for u in range(3):
 e=1 if u==0 else -1
 a=[sparse(c['a'][u],B,e,1)]+[sparse(z,K,e,T) for z in f['p'][u][1:]]
 assert len(a)==2*J+1 and not a[-1]
 P.append(a)
def lin(pairs):
 r={}
 for a,m in pairs:
  for k,v in a.items():r[k]=r.get(k,0)+m*v
 return {k:x for k,x in r.items() if x}
def deriv(a,u): return {k:k[u]*v for k,v in a.items() if k[u]}
sn=[0,1,0,-1] if n==2 else [0,1,1,0,-1,-1]
cs=[2,0,-2,0] if n==2 else [2,1,-1,-2,-1,1]
def conv(a,b,tab=sn):
 D={};m=2*n
 for (i,j),v in a.items():
  for (k,l),w in b.items():
   t=tab[(i*l-j*k)%m]
   if t:
    h=(i+k,j+l)
    D[h]=D.get(h,0)+t*v*w
 return D
h,x,y=[p[0] for p in P]
I={(0,0):T}
nP=lin([(h,n),(I,1)])
E=lin([(conv(nP,nP,cs),1),(nP,-2*n*T)])
e=sum(abs(z) for z in E.values())/arb(2*n*n*T*T)
print('||P²-P||_1',e.str(10),flush=True)
assert B<=28 and e<arb('1e-12')
def residual(a,b):
 return sum((abs(q*a.get(k,0)/T-s*b.get(k,0)/T**2) for k in a.keys()|b.keys()),arb(0))
for i,v in enumerate((x,y)):
 d=residual(deriv(h,i),conv(v,h))
 print('||D P||_1',i,d.str(10),flush=True)
 assert d<arb('1e-11')
def l1(a):return sum(map(abs,a.values()))/arb(T)
assert l1(h)<2 and l1(x)<5 and l1(y)<5
def sqpoly(A,B):
 r=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):
   r[i+j]+=sum(v*b.get(k,0) for k,v in a.items())
 return r
def integ(a,w):return sum((x*y for x,y in zip(a,w)),arb(0)) if len(a)<=len(w) else 1/0
def polyconv(a,b):
 return [lin([(conv(x,y),1) for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k]) for k in range(5)]
def dpoly(a):return [a[1],lin([(a[2],2)])]
def interpol(a,b,c,first):
 if first:return [a,{},lin([(c,1),(a,-1)])]
 return [a,lin([(a,-3),(b,4),(c,-1)]),lin([(a,2),(b,-4),(c,2)])]
# first interval: avoid repeating expensive high-frequency products
def bilinear(A,B,first):
 if not first:return polyconv(A,B)
 # use node pairs and integer Lagrange basis
 L=[[1,-3,2],[0,4,-4],[0,-1,2]]
 M=[[1,0,-1],[0,0,0],[0,0,1]] if B is H else L
 out=[[] for _ in range(5)]
 for i,a in enumerate(raw[id(A)]):
  for j,b in enumerate(raw[id(B)]):
   if not any(M[j]):continue
   v=conv(a,b)
   for k in range(5):
    z=sum(L[i][u]*M[j][k-u] for u in range(3) if 0<=k-u<3)
    if z:out[k].append((v,z))
 return [lin(v) for v in out]
S=arb(0);cal=[arb(0),arb(0)];sup=arb(0)
for j in range(J):
 a=R[j];d=R[j+1]-a
 raw={}
 for u in range(3):
  v=P[u][2*j:2*j+3]; b=interpol(*v,j==0 and u==0)
  raw[id(b)]=(b,v)
 H,X,Y=[t[0] for t in raw.values()]
 raw={k:t[1] for k,t in raw.items()}
 if j==0:
  for v in (H,X,Y):assert sum(l1(z) for z in v)<12
 U=[d*(a/(k+1)+d/(k+2)) for k in range(9)]
 W=[((a+d)/a).log() if j else arb(0)]
 for k in range(1,9): W.append(1/arb(k)-a/d*W[-1])
 def kinetic(v,w):return integ(sqpoly(dpoly(v),dpoly(v)),w)/(d*T)**2
 def energy(A,B,w,dc):
  # omit the constant coefficient of D H on the first piece only
  if dc:A[0]={};B[0]={}
  return (q*q*integ(sqpoly(A,A),w)/T**2+2*q*s*integ(sqpoly(A,B),w)/T**3+s*s*integ(sqpoly(B,B),w)/T**4)
 C=kinetic(H,W)+kinetic(X,U)+kinetic(Y,U)
 for i,v in enumerate((X,Y)):
  C+=energy([deriv(z,i) for z in H],[lin([(z,-1)]) for z in bilinear(v,H,j==0)],W,j==0)
  cal[i]+=2*pi*integ(sqpoly(v,v),U)/T**2
 C+=energy([lin([(deriv(xx,1),1),(deriv(yy,0),-1)]) for xx,yy in zip(X,Y)],bilinear(X,Y,j==0),U,False)
 # Bernstein coefficients bound squared angular norm
 poly=sqpoly(H,H)
 from math import comb
 for k in range(5):
  z=sum(arb(poly[i])*comb(k,i)/comb(4,i) for i in range(k+1))/T**2
  if z.upper()>sup:sup=z.upper()
 print('piece',j,(pi*C).str(13),flush=True)
 S+=pi*C
assert d>0 and arb('.03')<R[1]<arb('.1')
# See SU2_SU3_BPS_VORTEX.md for analytic perturbation estimates.
eps=arb('0.00001')
upper=(S.sqrt()+eps)**2
print('model',S.str(22),'corrected upper',upper.str(20),'BPS',(4*pi*pi/n**2).str(18))
print('H² sup',sup.str(14),'integrated X,Y',*[v.str(14) for v in cal])
assert tag in ('su','short')
assert upper<arb((('9.87617','4.38754') if tag=='su' else ('10.044','4.445'))[n-2])
assert Decimal(f['r'][-1])==Decimal(n)*(Decimal('1.2') if tag=='su' else Decimal('.5'))
assert sup<arb('.250001' if n==2 else '.222223')
assert all(x<arb((('.290','.259') if tag=='su' else ('.263','.240'))[n-2]) for x in cal)
print('PASS seconds',round(time.monotonic()-start,2))
