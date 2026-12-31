"""Independent SU(3) recombination from deposited node tables with Weyl alternating sums."""
from independent import R,ctx,fac,defaultdict,err,rd,lru_cache,ceil,product,out,re
from fractions import Fraction
from itertools import permutations
from collections import Counter
import math
reps=[(p,n-p) for n in range(13) for p in range(n+1)]
dim=lambda a:(a[0]+1)*(a[1]+1)*(2+sum(a))//2
du=lambda x:x[::-1]
def proj(r):return r[0]-r[2],r[1]-r[2]
def orbit(a):
 p,q=a
 for r in permutations((p+q+2,q+1,0)):
  yield proj(r),1 if (r[0]-r[1])*(r[0]-r[2])*(r[1]-r[2])>0 else -1
@lru_cache(None)
def weights(a):
 # GT patterns, including inner multiplicities
 p,q=a
 return Counter(proj((k,i+j-k,p+2*q-i-j)) for i in range(q,p+q+1) for j in range(q+1) for k in range(j,i+1))
def mult(a,b,c):
 i,j=next(orbit(c))[0]
 return sum(s*weights(a)[i-h,j-k] for (h,k),s in orbit(b))
small=[a for a in reps if sum(a)<=5 and sum(a)]
couple={}
for a,b in product(small,repeat=2):
 v={c:mult(a,du(b),c) for c in reps}
 assert min(v.values())>=0 and sum(dim(c)*x for c,x in v.items())==dim(a)*dim(b)
 couple[a,b]=[(c,x) for c,x in v.items() if x]
plan=[(a,b) for a,b in product(reps,repeat=2) if mult((1,0),du(a),b)]
v={(0,0):1}
steps=[(1,0),(0,1),(-1,-1),(-1,0),(0,-1),(1,1)]
co={a:[] for a in reps}
for n in range(60):
 for a in reps:
  x,y=next(orbit(a))[0]
  co[a].append(sum(s*v.get((x-i,y-j),0) for (i,j),s in orbit((0,0))))
 w=defaultdict(int)
 for (x,y),z in v.items():
  for i,j in steps:w[x+i,y+j]+=z
 v=w
def raw(a,b):
 return sum(x*(b/6)**n/fac(n) for n,x in enumerate(co[a]) if x)+err(2*dim(a)*b**60/fac(60))
class Data:
 def __init__(self,j):
  b=R(j)/10**6;self.b=b
  self.C=C=raw((0,0),b);self.c=c=raw((0,0),2*b)/C**2
  u={a:raw(a,b)/(dim(a)*C) for a in reps};u[0,0]=R(1)
  self.u=f=u[1,0];assert b*f<1
  rem=b.exp()/C-sum(dim(a)**2*u[a] for a in reps)
  assert rem>0
  self.pad=6*rem*b.exp()
  self.P=[sum(R(dim(a))/dim(j)*u[a]*u[j]**3 for a,j in plan if (j[0]-j[1])%3==l) for l in range(3)]
  xx=sum((dim(i)*u[i]**3)**2 for i in small)
  yy=sum(dim(a)*dim(d)*(u[a]*u[d])**5*sum(m*dim(z)*u[z] for z,m in pairs) for (a,d),pairs in couple.items())
  self.pos=1+16*xx+88*xx**2+32*yy+208*xx**3+256*xx*yy
  def sm(n):return rem**n+sum(u[a]**n for a in reps[1:])
  self.den=1+sm(16)
  self.e=2*sum(w*sm(16-k)*c**k*f**(4 if k==1 else 6) for k,w in enumerate((0,16,120,464)) if k)
point=lru_cache(None)(Data)
def node(j):
 n=j//1000
 def rows(f):return [l.split() for l in rd('A/data/%s-%s.txt'%(n,f)).splitlines() if l.strip()]
 def pad(t):return R(t)*R('1.00000000000001')
 z={'Vo':R(0)}
 for line in rows('sums2')+rows('c4'):
  k=line[0]
  if k in ['Zn','TCL','G0','V0','V6']:z[k]=pad(line[1])
  elif k=='DT':
   for col,name in [(3,'D'),(4,'K')]:z[name,int(line[1]),int(line[2])]=pad(line[col])
  elif k=='C4':
   if line[2]=='48':
    for name,i in zip(['np','pl','gg','fa'],[6,8,10,12]):z[name]=pad(line[i])
   else:z['Vo']+=int(line[2])*pad(line[4])
 if j<2430000:
  for l in rows('zsum'):z['Z'+l[0]]=pad(l[1])
 for typ in ['rms','quart']:
  for f,k,value in rows(typ):z[typ,int(f),int(k)]=R(value)/10**14
 for i in range(3):
  r=rows('O'+str(i))[1:]
  w=[int(l[0]) for l in r]
  def grid(t):return int(Fraction(t)*10**15)+2 if Fraction(t) else 0
  a=[[grid(t) for t in l[1:]] for l in r]
  assert a==list(map(list,zip(*a)))
  sq=[sum(x*y for x,y in zip(row,col)) for row in a for col in a]
  assert max(sq)<2**127
  z['N'+str(i)]=R(sum(x*x for x in sq)).root(4)/10**15
  if not i:z['row']=R(max(sum(x for x,j in zip(row,w) if j==4) for row,d in zip(a,w) if d==4))/10**15
 return z
nodes={j:node(j) for j in (2370000,2400000,2430000)}
def cell(l,r):
 hi=2400000 if r<=2400000 else 2430000;lo=hi-30000
 x,y,p,q=map(point,(l,r,lo,hi))
 t=(y.b/p.b).log()/(q.b/p.b).log()
 g=min(2*(q.b/p.b).log()-(q.C/p.C).log(),(q.u/p.u).log())
 assert g>0
 h=t+((1-t)*p.C.log()+t*q.C.log()-y.C.log())/g
 z={}
 for k,b in nodes[hi].items():
  a=nodes[lo][k]
  z[k]=b if k[0] in ('K','Z') or r==hi or a>b or a==0 else a*(h*(b/a).log()).exp()
 low=16*((x.pos-y.e)/y.den).log()+4*(384*9*x.u**6+768*9*x.u**10).log1p()
 G=[];H=[];F=[]
 for f,start in enumerate((4,2,4,0)):
  near=z.get('N'+str(f),R(0))
  lev=[j for j in range(start+1,25) if ('D',f,j) in z]
  costs=[]
  for cut in (range(start,25) if hi==2400000 else [24]):
   k=sum((z['K',f,j] for j in lev if j>cut),R(0))
   far=(k*y.c**24*(1+z['ZZn']+z['ZTCL'])).sqrt() if hi==2400000 else R(0)
   N=near+far
   d,e,a=R(0),R(0),R(0)
   for j in lev:
    if j<=cut:
     d+=z['D',f,j];e+=z['rms',f,j]
     a+=min((z['D',f,j]*z['rms',f,j]).sqrt(),z['quart',f,j])
   b=min(a,e)
   costs.append((N+d,N+e,(N**4+4*N**3*b+6*(N*b)**2+4*N*b*a*a+a**4).root(4)))
  for v,c in zip((G,H,F),zip(*costs)):v.append(min(c)+(z['G0'] if f==0 else 0))
 tot=z['np']+z['pl']
 rem=max(tot-x.u*x.u*sum(x.P),R(0))
 v=[]
 for twist in [False,True]:
  mag=sum(y.P) if not twist else (sum(a*a for a in y.P)-sum(x.P[i]*x.P[i-1] for i in range(3))).sqrt()
  a=min(tot,y.u*y.u*(mag+y.pad)+rem)
  v.append(((a*a+z['gg']).sqrt()+z['fa'])**2)
 assert v[1]<=v[0]
 B=[];S=[]
 for k in range(4):
  T=1+z['Zn']+z['TCL']-6*k*x.u**4
  b=z['Vo']+16*((3-k)*v[0]+k*v[1]);d=z['V0']+z['V6']
  B.append(T**4+4*T*T*(b+d)+2*(b+d)**2)
  def extra(a,V):return 4*(T+a)*((b*z['row']).sqrt()+(d*a).sqrt())**2+sum(n*j**4 for n,j in zip((1,6,12,8),V))
  S.append(B[-1]+extra(G[0],G))
  if k==0:avg=extra(H[0],F)
 def double(c):return sum((sum(c[t+i+j]**2 for i,j in product((0,1,1),repeat=2))/9)**2 for t in (0,1,1))/3
 cost=2*min(double(S),double(B)+4*max(S)**3*avg).log()-low
 return ceil(cost)
rows=re.findall(r'^add (\d+) (\d+) (\d+)',rd('A/logs/nodeA.refined').split('precision 512')[0],re.M)
assert len(rows)==72
for l,r,z in rows+[('2409227','2409228','54300422666')]:
 value=cell(int(l),int(r))
 print(l,r,value)
 assert value==int(z),(value,z)
print('PASS SU3',ctx.prec)
