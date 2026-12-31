"""Outward loss reassembly. Only proposals for heat times, grid and tilt use binary64."""
if not __debug__:
    raise SystemExit("Certificate scripts require Python without -O or -OO")
import sys,math,bisect
from functools import lru_cache
from flint import arb as B,ctx
ctx.prec=int(sys.argv[1])
assert ctx.prec in (256,512)
def lo(x):return x.lower()
def hi(x):return x.upper()
def H(x,y):return B(x).union(B(y))
PI=B.pi();YM=1-(B(1)/4).cos();S2M=2*YM-YM*YM
def thermal(t):
 if t==0:return hi(1/(2*PI))
 return hi(t/((2*PI*t).exp()-1))
def tsn(t):
 if t==0:return hi(1/(2*PI))
 return hi(t/(2*(PI*t).sinh()))
ts=list(range(-20,31))+list(range(35,81,5))
tc=[(x,y,max(x,-y,0)) for x,y in zip(ts,ts[1:])]
hf=[thermal(B(t)/10) for x,y,t in tc]
sf=[tsn(B(t)/10) for x,y,t in tc]
nu=[j/4 for j in range(19)]
expnt=[[hi((B(n)*y/10).exp()) for x,y,t in tc] for n in nu]
eneg=[hi(B(-2*n).exp()) for n in nu]
epos=[hi(B(8*n).exp()) for n in nu]
h2=thermal(B(2));h8=thermal(B(8))
# All energies in tenths. Last edge deliberately large.
edges=[-66,44,54,64,84,100,120,145,170,190,220,250,280,310,340,373,410]
for i in range(16):edges.append((edges[-1]*11+9)//10)
while edges[-1]<40000000:edges.append((edges[-1]*27+19)//20)
E=[B(v)/10 for v in edges]; M=[(e**(B(2)/3)) if e>0 else B(0) for e in E]
R={}
for line in open('results/rates%d.txt'%ctx.prec):
 w=line.split()
 if w[0]=='kappa':
  ke=[B(x) for x in w[2:]]
  continue
 i,j,k=map(int,w[:3]);assert (i,j,k) not in R
 assert i or 65<=int(w[4])<=150
 R[i,j,k]=int(round(float(w[3])*1000000))-1
assert len(R)==3094 and min(v for (i,j,k),v in R.items() if not j)>240000
assert len(ke)==35 and ke[0]==0 and ke[-1]==1
for i in range(1,35):assert abs(ke[i]-(B(100)**(B(i-1)/33))/100)<B('1e-12')
# Pad printed endpoints on BOTH sides. The worker takes midpoints of Arb powers.
km=[lo(v-B('1e-11')) for v in ke];kp=[hi(v+B('1e-11')) for v in ke]
me=[B(i)/1000 for i in [0,17,25,36,50,69,87,109]]
qe=[B(i)/1000 for i in list(range(-75,406,40))+[440]]
def overlap(a,b,low,high):
 return max(0,bisect.bisect_left(high,a)-1),min(len(high)-2,bisect.bisect_right(low,b)-1)
@lru_cache(None)
def rmin(i,I,j,J,k,K):
 assert 0<=i<=I<=33 and 0<=j<=J<=6 and 0<=k<=K<=12
 return lo(B(min(R[a,b,c] for a in range(i,I+1) for b in range(j,J+1) for c in range(k,K+1)))/1000000)
# Validate a rectangular D-table before using any entries.
cells=[(0,500,600),(500,1000,500),(1000,1500,252),(1500,2000,170),(2000,3000,127)]
tab={}
for name,tag in [('ltabrows','d'),('ltabrowsx','x')]:
 rows=[tuple(map(int,l.split())) for l in open('data/'+name+'.txt')]
 values=open('data/%s%d.txt'%(tag,ctx.prec)).readlines()
 assert len(values)==len(rows)
 for i,((a,b,p,P,t,T,v,V),line) in enumerate(zip(rows,values)):
  ind,d=line.split()[:2];assert int(ind)==i and not p and t%1000==0 and t+1000==T and v<V
  assert (a,b,P) in cells
  debit=max(B(0),hi(-B(d)+B('1e-7')))
  tab.setdefault(((a,b,P),t//1000),[]).append((v,V,debit))
for c in cells:
 for t in range(-5,6):
  r=sorted(tab[c,t]);assert r[0][0]==-33000 and r[-1][1]==205000
  assert all(f[1]==g[0] for f,g in zip(r,r[1:]))
@lru_cache(None)
def dloss(cs,t,e,f):
 return max(v for c in cs for x,y,v in tab[c,t] if x<f*500 and y>e*500)
# Exterior t regions. Give each energy band its own bound, without a difference.
def outside(k,rate,lam):
 a=lo(M[k]);m=B(0) if rate is None else a
 minus=hi(B(75)*m/1000); plus=hi(B(44)*m/100)
 neg=h2;pos=h8
 if m>0 and rate>0:
  if minus>2:
   c=lo(B(75)*m/1000)
   neg=min(neg,max(thermal(c),hi(B('1.01')*tsn(B(2))*((-rate*m).exp()+(-B('.54')*m).exp())),min(lam,h2)))
  if plus>8:
   c=lo(B(44)*m/100)
   pos=min(pos,max(thermal(c),hi((B('1.01')*h8*tsn(B(8))*((-rate*m).exp()+(-B('.78')*m).exp())).sqrt()),hi((lam*h8**3).sqrt().sqrt())))
 return neg,pos
def bands(a,b,u,v,first):
 A=H(a,b); d=lo((1-A*A).sqrt()); e0=lo(a/v.sqrt())
 e1=hi(1/d.sqrt() if first else b/(u*d).sqrt()); p=hi(2*b/(1+d)*(v/d).sqrt())
 w=B(1) if first else lo(u/(b*b))
 assert w>=1
 cs=tuple(c for c in cells if e0*10000<c[1] and e1*10000>c[0])
 valid=bool(cs and e1*10000<=3000 and all(p*10000<=c[2] for c in cs))
 lev=[hf]; out=[(h2,h8)]
 for k,(g,f) in enumerate(zip(edges,edges[1:])):
  row=hf.copy();ext=(h2,h8)
  if valid and f<=410:
   for j in range(-5,6):row[j+20]=min(row[j+20],dloss(cs,j,g,f))
  m=lo(M[k]); n=hi(M[k+1])
  if m*me[-1]>=1 and p*25<m.sqrt():
   kl=lo((e0*m.sqrt()/4).sqrt()) if e0>0 else B(0)
   kh=hi((e1*n.sqrt()/4).sqrt())
   lam=hi((-B('1.5')*max(lo(B('6.6')*w),lo(B('.82')*E[k].sqrt()))).exp()) if kh>1 else B(0)
   if kl>1:
    row=[min(y,lam) for y in row]
    ext=(min(lam,h2),min(h8,hi((lam*h8**3).sqrt().sqrt())))
   else:
    i,I=overlap(kl,min(kh,B(1)),km,kp)
    j,J=overlap(lo(1/n),hi(1/m),[lo(x) for x in me],[hi(x) for x in me])
    X=lo(4*PI*max(w,lo(m/16)))
    ext=outside(k,rmin(i,I,j,J,0,12),lam)
    for c,(x,y,t) in enumerate(tc):
     l=lo(B(x)/10/(m if x<=0 else n));h=hi(B(y)/10/(m if y>=0 else n))
     if l<qe[0] or h>qe[-1]:continue
     j0,j1=overlap(l,h,qm,qp)
     rr=rmin(i,I,j,J,j0,j1)
     if not rr>0:continue
     Xmin=X+PI*x/10
     assert Xmin>6
     val=hi(sf[c]*((-rr*m).exp()+(-Xmin).exp())/(1-(-2*Xmin).exp()))
     row[c]=min(row[c],max(val,lam))
  lev.append(row);out.append(ext)
 for k in range(len(lev)-2,0,-1):lev[k]=[max(x,y) for x,y in zip(lev[k],lev[k+1])]
 return lev,out,hi(v/d)<B('1.21')
qm=[lo(x) for x in qe];qp=[hi(x) for x in qe]
NR=8
def mass(A,U,E,nu,s,sg,small=False): # tilted heat mass: (a/2) sum S^2 e^{-nu t} 1(E'<=E), upper bound over the ball (A,U), all y in [0,YM]
    d=(1-A*A).sqrt();k0=2/(1+d);su=U.sqrt() if not small else hi(U).sqrt();n1=B(nu)/d;s=B(s);tau=s*A/(2*su);dl=2*n1*su/s
    K=su*s*(dl-4*sg)+(dl*dl-4*sg*dl)*s*A/(4*su);ex=-n1*(k0*U-2*sg*A)+s*(B(E)*d.sqrt()/2+4*sg*su)-2*tau
    if small:                                         # nu=0, a^2<=u<=u1 : tau=s a/(2 sqrt u) in [0,s/2]
        su=B(0).union(hi(su));tau=B(0).union(hi(s/2));K=-4*sg*su*s;ex=s*(B(E)*d.sqrt()/2+4*sg*su)
        if sg>0: F=(su/s+B('.4732')*A/2)/2*(tau/4).exp()
        else:
            T=hi(2*s*s*A);K=hi(K)
            if not T<B(.4): return None
            F=2*su/(2*s)*hi(tau).exp()*(K*YM+K*T*S2M/(1-2*T)).exp()
    elif hi(K)<=0: F=(su/s+B('.4732')*A/2)/2*(tau/4).exp()
    else:
        K=hi(K);K=K if K>0 else B(0);T=hi(K*hi(tau));F=B(0)
        if not T<B(.4): return None
        for i in range(NR):
            r=B(i/(2*NR)).union(B((i+1)/(2*NR)));rFirst=1-r;z=1-2*T*rFirst;X=r/rFirst+2*r*T
            F+=1/rFirst*(K*YM+K*T*S2M*rFirst/z*(2*r*hi(tau)+X/(1+X))).exp()/(1+z*(r/rFirst)*(max(B(0),lo(1-hi(tau)))))
        F=F/NR*su/(2*s)*hi(tau).exp()
    v=hi(F*ex.exp());return v if v.is_finite() and v>0 else None
def fmass(a,u1,u0,E,nu,s,sg):
    su=math.sqrt(u1);tau=s*a/(2*su);dl=2*nu*su/s;K=su*s*(dl-4*sg)+(dl*dl-4*sg*dl)*s*a/(4*su);ex=-nu*(u0-2*sg*a)+s*(E/2+4*sg*su)
    if K*tau>.4: return 1e300
    y=.03109;F=su/s/2
    if K>0: ex+=K*y+K*K*tau*y*.33;F/=1-K*tau*.3
    return F*math.exp(ex) if ex<300 else 1e300
# First rank trial parameters in machine arithmetic. Evaluate the selected
# coefficient envelope and heat mass again without floating-point shortcuts.
ef=[[float(x) for x in r] for r in expnt]; em=list(map(float,eneg));ep=list(map(float,epos))
def cell(a,b,u,v,first):
 lev,out,skip=bands(a,b,u,v,first); A=H(a,b); U=H(u,v)
 tot=B(0);af=float(b);u0=float(u);vf=float(v);su=math.sqrt(vf)
 for ix in range(int(skip),len(lev)):
  nxt=lev[ix+1] if ix+1<len(lev) else [B(0)]*len(tc)
  diff=[(j,hi(x-y)) for j,(x,y) in enumerate(zip(lev[ix],nxt)) if x>y]
  dfloat=[(j,float(z)) for j,z in diff]
  left,right=out[ix];l,r=float(left),float(right)
  ei=float(E[ix]); guesses=[]
  for j,n in enumerate(nu[:1] if first else nu):
   guess=max(max((x*ef[j][k] for k,x in dfloat),default=0.),l*em[j],r*ep[j])
   guesses.append((guess,j,n))
  exact={}
  for sg in (1,-1):
   c=4*su*sg; props=[]
   for val,j,n in guesses:
    ss=[f/max(ei/2+c,.5,abs(c)/16) for f in (.4,.6,.8,1.,1.2,1.5,2.)]
    if n and vf>3:ss.extend(f*n*math.sqrt(2*af*su*.0311/max(ei,1.)) for f in (.5,1.,2.))
    for st in ss:
     m=fmass(af,vf,u0,ei,n,st,sg)
     if m<1e299: props.append((val*m,j,st))
   for _,j,st in sorted(props)+[(0,0,.1/max(ei,1))]:
    assert st>0
    bound=mass(A,U,E[ix],nu[j],st,sg,first)
    if bound is None:continue
    if j not in exact:exact[j]=max(hi(left*eneg[j]),hi(right*epos[j]),max((hi(z*expnt[j][k]) for k,z in diff),default=B(0)))
    tot+=exact[j]*bound;break
   else:raise ArithmeticError('heat time')
 return hi(tot)
def grid(b):
 x=max(150,math.ceil((float(b)/.295)**2*100000))
 g=[x]
 while x<240000:
  x=(x*(125 if x<3000 else 108 if x<30000 else 105)+99)//100;g.append(x)
 while x<4000000:x=(x*5+3)//4;g.append(x)
 while x<200000000:x=min(200000000,2*x);g.append(x)
 return [B(x)/100000 for x in g]
def total(l,h):
 a=B(l)/1000000;b=B(h)/1000000;g=grid(b)
 # Explicit uniform infrared allowance for BOTH columns. See proof.
 ir=151*b**3
 tot=ir+cell(a,b,B(0),g[0],True)*g[0]
 for x,y in zip(g,g[1:]):tot+=cell(a,b,x,y,False)*(y-x)
 assert E[-1]>=4000000
 loss=hi((tot+B('1e-12'))/(2*PI**2))
 print('L',l,h,int((loss*100000).upper().ceil().unique_fmpz()),len(g),loss.str(18),ir.str(8),flush=True)
spins=[0,2000,2500,3200,4000,5000,6500,8000,10000,13000,17000,22000,28000,35000,42000,46000,50000]
for i in (list(map(int,sys.argv[2:])) or range(16)):total(spins[i],spins[i+1])
