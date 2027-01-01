from flint import arb as A,ctx,__version__,__FLINT_VERSION__
import resource,sys
ctx.threads=1
def out(tag,*xs):
 print(tag,*[x.str(22) if isinstance(x,A) else x for x in xs],flush=True)
def R(i,j=1):return A(i)/j
def check(ok):
 if not ok: raise ArithmeticError("uncertified")
def speed(n):
 # s = sin^2(theta). For 0<=X<=1 the factor s/(1+sX^2)^2 increases in s.
 def P(h,s):return (1-s+((1-s)**2+4*h*h*s).sqrt())/2
 S=[(pi*j/(2*n)).sin()**2 for j in range(n)]+[A(1)]
 def row(i):
  h=R(i,n)
  p=[P(h,s) for s in S] if i else [1-s for s in S]
  X=[(h/b)**2 for b in p] if 0<i<n else [A(int(i==n))]*(n+1)
  X[-1]=A(1)
  return h,p,X
 def term(z,t):return 4*z*(1-t)/(1+t*z)**2
 a,l,u=row(0)
 lo=hi=A(0)
 for i in range(1,n+1):
  b,r,v=row(i)
  lower=upper=A(0)
  for j in range(n):
   z,y=S[j],S[j+1]
   # at 0,1 take p=0; limiting X in [0,1]
   lower+=(l[j+1]*(1-y+term(z,v[j+1]))).sqrt()
   upper+=(r[j]*(1-z+term(y,u[j]))).sqrt()
  hi+=(b/(b+A('.430')*pi*lower/(2*n)))**2
  lo+=(a/(a+A('.423')*pi*upper/(2*n)))**2
  a,l,u=b,r,v
 out('speed423lower/430upper',lo/n,hi/n)
 check(lo/n>R(1,4) and hi/n<R(1,4))
 for z in [A('0.465351770887'),A('0.465351770888')]:
  out('chord',z,1+z/(1+z)-2*z*(1+1/z).log()-R(1,4))
def logZ(b,j):
 tail=(-b*R(201,2)).exp()/(1-(-b).exp())
 return j*(sum(((-b*(2*k+1)/2).exp()).log1p() for k in range(100))+A(0).union(tail))
def profiles(n,V):
 # z clustered at the transparent edge; length and field precomputed on v mesh
 def B(v):
  s=v*v;t=1-s
  return ((1+3*s).sqrt()/t**3,(1+s)/t**2,t.sqrt(),((1+3*s)/t).sqrt())
 data=[B(R(j,V)) for j in range(V)]
 check(R(27,64)*data[V*3//4][1]>1)
 mesh=[]
 for i in range(n):
  a,b=[1-R(l,n)**2 for l in (i+1,i)]
  # return lower/upper integrals via list thresholds
  mesh.append((a,b,b-a))
 return data,mesh
def actions(D):
 F=[];G=[]
 for a,b,w in mesh:
  z=b**3; f=A(0)
  for bp,bm,j,k in data[1:]:
   y=1-bp*z
   if not y>0:break
   f+=j*(y.max(0)/D.upper()).min(1).sqrt()
  F.append((f/(V*b),w))
  if a<R(3,4):continue
  z=a**3;g=A(0)
  for idx in range(V*3//4):
   y=1-data[idx][1]*z
   if y<=0:break
   g+=data[idx+1][3]*(y.max(0)/D.lower()).min(1).sqrt()
  G.append((g/(V*a),w))
 return F,G
def wgt(x):
 # sech x = 2 exp(-x)/(1+exp(-2x)); use exact half-angle formula
 v=4*(-x).exp().atan()/pi
 return v*(2-v)
def report(mode):
 old=mode==0; box=mode==2
 def par(o,c,e):return A(o) if old else A(c,e) if box else A(c)
 H=par('125.20','125.13','.11');W=par('80.3692','80.3625','.0077')
 Z=par('91.1880','91.1879','.0020');me=par('.00051099895','.00051099895069','1.6e-13')
 ia=par('137.035999','137.035999177','.000000021')
 az=par('127.951','127.951','.020'); sw=par('.23122','.23122','.00006')
 GF=par('1.1663785e-5','1.1663785e-5','6e-12')
 G=par('6.67430e-11','6.67430e-11','1.5e-15')
 c=A(299792458);joule=A('1.602176634e-10');hbar=A('6.62607015e-34')/(2*pi)
 P=A('1.220890e19') if old else (hbar*c**5/G).sqrt()/joule
 hc=A('1.973269804e-16') if old else hbar*c/joule
 gz=4*pi/(az*(1-sw));beta=41/(96*pi*pi)
 def inv(q):
  t=A(7,3)
  for _ in range(ctx.prec//6+8):
   t=1/gz-beta*((P**2/(2*pi*Z**2)).log()-q.log()-t.log())
   check(t>4 and t<10)
  return t
 def scales(q):
  t=inv(q); r=q*(pi*t).sqrt()/P;chi=(1+1/(t*gz))/2
  C=P**2*r**3/(1-beta/t)
  # condensed (fourth power) K
  K=((R(32,9)**4)*(pi*t*q)**7*(H/(2*P))**6*chi**2/(1-beta/t)**4).root(4)
  return r,C,chi,K,1/t
 out('mode',mode,P,H,W,1/(A(2).sqrt()*GF).sqrt())
 def Qedge(k):
  q=A('5e12','4e12'); target=k*opt
  for _ in range(ctx.prec//6+10):
   t=inv(q)
   q=((target*(1-beta/t)*R(9,32))**4*(2*P/H)**6/((1+1/(t*gz))/2)**2).root(7)/(pi*t)
   check(q>10**12 and q<9*10**12)
  if not box:
   eps=A(2)**(-(ctx.prec-60))
   check(scales(q*(1-eps))[3]<target and scales(q*(1+eps))[3]>target)
  return q
 for k in ['0.1','0.25','0.3','0.5','2','1']:
  q=Qedge(A(k));out('sharp'+k,q)
  if k=='1':print('full',q)
 r,C,chi,K,g=scales(q)
 d=2*(R(9,13)**3*q).sqrt()/H
 L=16*C/(9*q*R(4,13)); B=q/(2*r*r); D=9*q*R(4,13)
 check((d**3-4*chi*r*L**2).contains(0))
 out('edge g/eta/chi/r/d/L/s/Eb',g,g*beta,chi,r*hc,d*hc,L*hc,d/(pi*L),C/L**2)
 out('EW W2/H2/sqrtB/BW/BH/rH/rW',W**2,H**2,B.sqrt(),B/W**2,B/H**2,(q/2).sqrt()*hc/H,(q/2).sqrt()*hc/W)
 out('phi/Tkk/integral/area_bits/DH',D/(4*pi*(P*r)**2),-D/(16*(pi*r)**2),-D/(32*pi*r*r),pi*(r*P)**2/log2,ia*(me/P)**2/2)
 Qodd=(P/H)**2/(2*pi*(1/gz-2*beta*(H/Z).log()))
 t=Qodd
 for _ in range(8):
  v=(P/H)**2/(2*pi*(1/gz-beta*((H/Z)**2*t/(t+1)).log()))
  t=(v+(v*v+4*v).sqrt())/2
 v=2*(P/W)**2/az
 out('BF odd/even/W',Qodd,t,(v+(v*v-2*v).sqrt())/2)
 out('D shift',t-Qodd)
 f,Gup=actions(1-(W/H)**2)
 masses=[me]+list(map(A,['.00216','.00470','.0935','.1056583755','1.273','1.77693','4.183','172.6']))
 def blocked(q,u):
  factor=(2*(q*u).sqrt()/H).lower()
  return sum(sum(w*wgt(factor*m.lower()*a) for a,w in f) for m in masses)/9
 for q,u in [(A('5.28e12' if box else '5.31e12'),A('.696')),(A('4.5e12'),R(1,2))]:
  r,C,chi,K,g=scales(q)
  d=2*(q*u**3).sqrt()/H;om=(4*chi*r/d**3).sqrt()
  check(om*C>(9*q).sqrt())
  pop=q==A('4.5e12')
  y=9*q/(16*C) if pop else om
  # minimize upper estimate for finite-path loss with epsilon=2dy
  e=2*d*y
  loss=R(4,3)*e*(1-e.log())
  loss0=(R(12,100000)+24*d*y*A(100000).log())/9
  Ie=0 if pop else sum(w*wgt((2*me*(q*u).sqrt()/H).upper()*a) for a,w in Gup)/9
  v=1-u+u*Ie-loss0
  gap=(u**9).root(4)*v-K
  out('low q/r/Ie/loss/v/gap/cut/optimizedLoss',q,r*hc,Ie,loss0,v,gap,om*C/(9*q).sqrt(),loss)
  check(gap>0 and (not pop or v>A('.498')))
 q=A('5.40e12' if box else '5.38e12')
 r,C,chi,K,g=scales(q)
 b,c1,c2=[blocked(q,A(k)) for k in ('.4','.62','1')]
 p=R(9,4); z=R(2,5)*me*2*(8*q).sqrt()/H
 check(z>3 and (W/H)**2>A(7).sqrt()/16/R(3,4)**3)
 U=[A('.4')**p,A('.62')**p*(1-A('.62')*(1-b)),opt/(1-c1)**p,A(2)**p*2*c2,4*A(2)**p*(-z).exp()]
 out('high r/K/B/upper',r*hc,K,b,c1,c2,*U)
 check(all(x<K for x in U))
 B=blocked(A('1e12'),A('.1'))
 check(B<A('.06') and scales(A('1e12'))[3]>A('.1')**p)
 peak=allpeak=A(0)
 for i in range(18):
  q=A('1e12')*(1+R(i,4)); k=scales(q)[3]
  z=(k*p/A('.94'))**R(4,13)
  load=1-A('.94')*z-k/z**p
  pure=1-A('.94')*k**R(4,9)
  def bits(s):return 9*(q+A('2.5e11'))*(9*s.max(A('.06'))/16+lz)/log2
  # also evaluate closed envelope with reduced interval dependency
  cap=1-A('.94')*z*R(13,9)
  check(load.overlaps(cap))
  peak=peak.max(bits(cap));allpeak=allpeak.max(bits(pure))
 out('load B/peak/freecap',B,peak,allpeak)
 check(peak<A('9e12') and allpeak<A('2.80e13'))
out('versions',__version__,__FLINT_VERSION__)
for prec in (256,512):
 ctx.prec=prec; pi=A.pi();log2=A(2).log();lz=logZ(A(9),4)
 out('prec',prec);opt=R(9,13)**R(9,4)*R(4,13)
 out('x/M',2*R(9,13)**R(3,2),8*opt**2)
 for b,n,j in [('6.87458295862587',16,4),('8.287827133597',32,4),('5.44552177575',16,2),('6.87458295862587',32,2),('9.270034242177',52,4),('10.66557894977',104,4)]:
  b=A(b); out('bits',j,n,(logZ(b,j)+b/n)/log2)
 nt=A('1.62e14');p=R(3,200)
 out('population',(nt*(-p*p.log()-(1-p)*(1-p).log())-(nt+1).log())/log2)
 V=320;data,mesh=profiles(512,V)
 for mode in [0,1,2]:report(mode)
 speed(416)
 out('success rss KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
