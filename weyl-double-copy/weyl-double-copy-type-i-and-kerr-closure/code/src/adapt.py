exec(open('kerr.py').read().split('K=[]')[0])
N=Ctx(('k','l','m','n','h','V','W','T'))
k,l,m,n,h,V,W,T=N.g;Z=1+V*W;I=N.k(1);O=N.k(0)
vals=[k+l*W,m*V+n*Z,2*h/3,k*V+l*Z,m+n*W,1/T,I,I,I,V,W,Z]
def evp(p):
 ans=O
 for ix,c in p.to_dict().items():
  val=N.k(int(c))
  for j,i in enumerate(ix):
   if i:val=val*vals[j]**int(i)
  ans=ans+val
 return ans
ev=lambda g:evp(g.n)/evp(g.d)
M0={o:[ev(g) for g in M[o]] for o in order}
def normdiff(g,am,bm):
 f=ev(g); L0=[ev(g.diff(i)) for i in range(12)]
 def d0(o):return sum(x*y for x,y in zip(M0[o],L0))+f*(am*M0[o][6]+bm*M0[o][7])/2
 return [Z*d0(o)-W*d0(y) if j==0 else d0(y)-V*d0(o) for o,y in ('pe','EP') for j in [0,1]]
X0=(r*z-t*w)/D;X1=(t*u-r*v)/D;Y0=(tp*z-rp*w)/D;Y1=(rp*u-tp*v)/D
F=[(X0,1,1),(X1,0,2),(Y0,2,0),(Y1,1,1),(3*X*a*b/(2*D),0,0),(u*v/(D*R**2),-1,1),((u*z+v*w)/(2*D*R**2),0,0),(w*z/(D*R**2),1,-1),(1/R,0,0)]
def fmt(f):return str(f.n)+' / ('+str(f.d)+')'
# Reduce all derivatives modulo P with leading monomial k*m before changing variables.
B0=ev(q(P)).n
lex=flint.fmpz_mpoly_ctx.get(N.names,'lex')
tolex=lambda p:lex.from_dict(p.to_dict())
B1=tolex(B0)
Actx=Ctx(('k','l','m','n','h','x','y','j','T'))
x,y,j,t0=Actx.g[5:];e0=Actx.k(0)
def convert(p):
 # map V=x/T², W=(y-T²/2)/x. y²=x*j+T^4/4.
 s=e0
 for ix,c in p.to_dict().items():
  ki,li,mi,ni,hi,vv,ww,tt=map(int,ix)
  val=Actx.k(int(c))
  for g,i in zip(Actx.g,ix[:5]):val=val*g**int(i)
  if vv>=ww: val=val*x**(vv-ww)*(y-t0**2/2)**ww*t0**(tt-2*vv)
  else:val=val*(y-t0**2/2)**ww*x**(vv-ww)*t0**(tt-2*vv)
  s=s+val
 Y=Actx.c
 def reduce(p):
  g=e0
  for ix,c in p.to_dict().items():
   i=list(map(int,ix));q=i[6]//2;i[6]%=2
   g=g+FR(Actx,Y.from_dict({tuple(i):int(c)}),Actx.one)*(x*j+t0**4/4)**q
  return g
 return reduce(s.n)/reduce(s.d)
def reduced(f):
 g=tolex(f.n)
 for _ in range(6):
  # integer polynomial division
  if not any(i[0]*i[2] for i in g.to_dict()):break
  g=divmod(g*24,B1)[1]
 assert not any(i[0]*i[2] for i in g.to_dict())
 return convert(g)/convert(f.d)/(24**_)
TAB=[[reduced(f) for f in normdiff(*row)] for row in F]
for i,row in enumerate(TAB):
 print(i,*map(fmt,row),sep='\n')
pickle.dump([[(f.n.to_dict(),f.d.to_dict()) for f in row] for row in TAB],open('tab.pkl','wb'))
from itertools import combinations
s=(a+b)/2
Z0=C.k(0)
W0=[[s*z/D,-s*w/D,Z0,Z0],[-b*v/D,b*u/D,Z0,Z0],[Z0,Z0,a*z/D,-a*w/D],[Z0,Z0,-s*v/D,s*u/D]]
W1=[[ev(g) for g in row] for row in W0]
W2=[[I,W,O,O],[V,Z,O,O],[O,O,I,W],[O,O,V,Z]]
def bracket(i,j):
 row=[]
 for c in range(4):
  f=sum(W1[i][y]*ev(der(M[o],W0[j][c]))-W1[j][y]*ev(der(M[o],W0[i][c])) for y,o in enumerate(order))
  for g0,g1 in L.prs:
   i0,i1=order.index(g0),order.index(g1)
   f=f+(W1[i][i0]*W1[j][i1]-W1[j][i0]*W1[i][i1])*ev(L.com(g0,g1,{o:C.k(int(y==c)) for y,o in enumerate(order)},Z0,0,0))
  row.append(f)
 return [sum(w0*W2[c][y] for c,w0 in enumerate(row)) for y in range(4)]
Braw=[bracket(i,j) for i,j in combinations(range(4),2)]
BB=[[reduced(z) for z in row] for row in Braw]
for row in BB:print('br',*map(fmt,row))
pickle.dump([[(f.n.to_dict(),f.d.to_dict()) for f in row] for row in TAB+BB],open('table.pkl','wb'))
# Pull back the derivative and bracket tables to the original normalized chart.
mapping=[k,l,m,n,h,V*T**2,(2*V*W+1)*T**2/2,W*Z*T**2,T]
def pull(p):
 acc=O
 for ix,c in p.to_dict().items():
  val=N.k(int(c))
  for j,i in enumerate(ix):
   if i:val=val*mapping[j]**int(i)
  acc=acc+val
 return acc
for row in TAB+BB:
 for f in row:
  assert all(g in [t0.n,(1+h0).n,-t0.n,-(1+h0).n] for g,z in facs(f.d) for h0 in [Actx.g[4]])
for row,form in zip(TAB,F):
 for g,f in zip(row,normdiff(*form)):
  p=f-pull(g.n)/pull(g.d)
  assert divmod(24*p.n,B0)[1]==0
print('all 36 derivative pullbacks passed, only T and 1+h denominators')
for row,raw in zip(BB,Braw):
 for g,f in zip(row,raw):
  p=f-pull(g.n)/pull(g.d)
  assert divmod(24*p.n,B0)[1]==0
print("all 24 bracket pullbacks passed")
