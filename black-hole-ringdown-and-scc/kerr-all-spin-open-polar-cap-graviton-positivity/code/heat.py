"""Fresh loss construction. Read only trial times, tilts and meshes from a
proposal stream. Use separate rate lookup, disk partitions, and tighter bridge
inequalities. No target Python modules imported, no signed totals as input.
"""
from flint import arb as R,ctx
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import math,sys
ctx.prec=288
def need(test,m):
 if not test: raise ArithmeticError(m)
def lines(path):return Path(path).read_text().splitlines()
def span(x,y,n=1):return R(x).union(R(y))/n
def hi(x):return x.upper()
def lo(x):return x.lower()
pi=R.pi();Y=1-(R(1)/4).cos()
def loss(t):
 return hi(1/(2*pi) if t==0 else t/((2*pi*t).exp()-1))
edgesT=[*range(-20,31),*range(35,81,5)]
bins=list(zip(edgesT,edgesT[1:]))
H=[loss(R(max(a,0,-b))/10) for a,b in bins]
thermal8=loss(R(8));thermal2=loss(R(2))
def bessel(t):return hi(loss(t)*(pi*t).exp())
B=[bessel(R(max(a,0,-b))/10) for a,b in bins]
dtab=defaultdict(list)
for key,path in [('d','ltabrows'),('x','ltabrowsx')]:
 coords=lines('data/'+path+'.txt')
 vals=lines('data/'+key+'512.txt')
 need(len(coords)==len(vals),key)
 for idx,s in enumerate(coords):
  a,b,p0,p,t,u,e,f=map(int,s.split())
  ix,v=vals[idx].split()
  need(int(ix)==idx and t%1000==0 and u==t+1000 and p0==0 and e<f,idx)
  dtab[(a,b,p),t//1000].append((e,f,max(R(0),hi(R('1e-7')-R(v)))))
def d_bound(charts,band,L,U):
 costs=[R(0)]
 for chart in charts:
  frontier=500*L
  for x,y,c in sorted(dtab[chart,band]):
   if y<=frontier: continue
   need(x<=frontier,(chart,x,frontier))
   frontier=y;costs.append(c)
   if frontier>=500*U:break
  need(frontier>=500*U,'uncovered beta')
 return max(costs)
rates={}
for row in lines('logs/alpha/rates512.txt')[:-1]:
 i,j,k,x,_,_=row.split()
 rates[int(i),int(j),int(k)]=lo(R(x)-R('0.000001'))
need(len(rates)==3094,'rate size')
kappa=[R(0)]+[(R(i)*R(100).log()/33).exp()/100 for i in range(34)]
invM=[R(p)/1000 for p in (0,17,25,36,50,69,87,109)]
tau=[R(p)/1000 for p in list(range(-75,406,40))+[440]]
def touch(a,b,grid):
 pad=R('1e-30')
 match=tuple(k for k,(x,y) in enumerate(zip(grid,grid[1:])) if not (b<x-pad or a>y+pad))
 need(match,(a,b))
 return match
@lru_cache(None)
def worst(ii,jj,kk):
 return min(rates[i,j,k] for i in ii for j in jj for k in kk)

# rational grid limits
def innerchoices(m,n):
 opt=[]
 for x,y in bins:
  a=R(x)/(10*(m if x<=0 else n));b=R(y)/(10*(n if y<=0 else m))
  opt.append(touch(a,b,tau) if a>=tau[0] and b<=tau[-1] else ())
 return opt
@lru_cache(None)
def bandmeta(L,U):
 m=lo((R(L)/10)**(R(2)/3));n=hi((R(U)/10)**(R(2)/3))
 return m,n,touch(1/n,1/m,invM),innerchoices(m,n)
def ceiling(L,U,params):
 w,p,eps0,eps1,charts=params
 row=H.copy();neg=thermal2;pos=thermal8
 if charts and U<=410:
  for j in range(-5,6):row[j+20]=min(H[j+20],d_bound(charts,j,L,U))
 if L<280:return row,neg,pos
 m,n,J,allowed=bandmeta(L,U)
 if not (m*109>1000 and p*25<m.sqrt()):return row,neg,pos
 kl=lo((eps0*m.sqrt()).sqrt()/2) if eps0>0 else R(0)
 kh=hi((eps1*n.sqrt()).sqrt()/2)
 vert=hi((-R('1.5')*max(lo(R('6.6')*w),lo(R('.82')*(R(L)/10).sqrt()))).exp()) if kh>1 else R(0)
 vmix=hi((vert*thermal8**3).sqrt().sqrt())
 if kl>1:return [min(v,vert) for v in row],min(neg,vert),min(pos,vmix)
 K=touch(kl,min(R(1),kh),kappa)
 r=worst(K,J,tuple(range(13)))
 if r>0:
  limit=lo(m*75/1000)
  if limit>2:neg=min(neg,max(loss(limit),hi(R('1.01')*bessel(R(2))*((-r*m).exp()+(-R('.54')*m).exp())),vert))
  limit=lo(m*44/100)
  if limit>8:
   thermal_out=hi(loss(limit)*(R('4.5')*(limit-8)).exp())
   pos=min(pos,max(thermal_out,vmix,hi((R('1.01')*thermal8*bessel(R(8))*((-r*m).exp()+(-R('.78')*m).exp())).sqrt())))
 for j,ks in enumerate(allowed):
  if not ks:continue
  rate=worst(K,J,ks)
  if rate<=0:continue
  x=pi*(4*max(w,lo(m/16))+R(bins[j][0])/10)
  need(x>6,x)
  c=hi(B[j]*((-(rate*m)).exp()+(-x).exp())/(1-(-2*x).exp()))
  row[j]=min(row[j],max(vert,c))
 return row,neg,pos
@lru_cache(None)
def weights(v):return [hi((R(y)*v/10).exp()) for x,y in bins]
def count(a,u,D,sg,v,s,first):
 # Cost of one signed column. Use 16 time intervals and a direct exponential
 # for the insertion instead of linearizing its time dependence.
 d=(1-a*a).sqrt(); V=R(v); S=R(s); E=R(D)/10
 if first:
  need(v==0,'first tilt')
  root=span(0,hi(u).sqrt()); heat=span(0,S/2)
  K=-4*sg*S*root
  exp0=S*(E*d.sqrt()/2+4*sg*root)
 else:
  root=u.sqrt();heat=S*a/(2*root)
  h=V/d
  K=2*h*(u-sg*a)+root*(a*h*h/S-4*sg*S)
  exp0=S*(E*d.sqrt()/2+4*sg*root)-2*heat-2*h*(u/(1+d)-sg*a)
 fac=root/(2*S)
 if hi(K)<=0:
  return hi((fac+R('.4732')*a/4)*(exp0+heat/4).exp())
 K=hi(K);time=hi(heat)
 T=hi(2*S*S*a) if first else hi(K*time)
 need(T<R('.4'),(D,v,s,T))
 acc=R(0)
 for j in range(16):
  r=span(j,j+1,32); rr=1-r
  z=1-2*T*rr
  # w <= alpha+K ; w >= alpha-K
  Dmin=1+z*r/rr*max(R(0),lo(1-time))
  Dmax=1+r/rr+2*T*r
  corr=(1-(-2*r*time).exp()/Dmax)*K*T*(2*Y-Y*Y)*rr/z
  acc+=corr.exp()/(rr*Dmin)
 return hi(fac*(exp0+time+K*Y).exp()*acc/16)
def panel(l,r,x,y,opts):
 a=span(l,r,10**6);u=span(x,y,10**5)
 d=lo((1-a*a).sqrt());w=lo(R(x)*10**7/r**2) if x else R(1)
 need(w>=1,'IR')
 cap=hi(R(2*r)/10**6*(R(y)/10**5/d).sqrt()/(1+d))
 el=lo(R(l)/10**6/(R(y)/10**5).sqrt());eh=hi(1/(w*d).sqrt())
 charts=[(a,b,p) for a,b,p in [(0,500,600),(500,1000,500),(1000,1500,252),(1500,2000,170),(2000,3000,127)] if el*10000<b and eh*10000>a]
 if eh*10000>3000 or any(cap*10000>p for a,b,p in charts):charts=[]
 energy=sorted({-66}|{k for k,sg in opts})
 need(energy[-1]>=4*10**7 and 44 in energy,'tail')
 prev=[R(0)]*len(H);value=R(0)
 for j in range(len(energy)-1,-1,-1):
  endpoint=energy[j]
  if j==0:
   if hi(R(y)/10**5/d)<R('1.21') and (endpoint,1) not in opts:break
   now,neg,pos=H,thermal2,thermal8
  else:now,neg,pos=ceiling(energy[j-1],endpoint,(w,cap,el,eh,charts))
  cur=list(map(max,prev,now))
  dif=[(k,hi(h-b)) for k,(h,b) in enumerate(zip(cur,prev)) if h>b]
  for sg in (-1,1):
   v,s=opts[endpoint,sg];need(0<=v<=4.5 and 0<s and math.isfinite(s),'proposal')
   wgt=weights(v)
   c=max([hi(neg*R(-2*v).exp()),hi(pos*R(8*v).exp())]+[hi(h*wgt[k]) for k,h in dif])
   value+=c*count(a,u,endpoint,sg,v,s,x==0)
  prev=cur
 return hi(value*(y-x)/10**5)
def hints():
 bySpin={}
 for line in lines('schedule'):
  tag,*args=line.split()
  if tag=='spin':key=tuple(map(int,args));bySpin[key]=[]
  elif tag=='u':
   proposal={};bySpin[key].append((*map(int,args),proposal))
  else:proposal[int(tag),int(args[0])]=tuple(map(float,args[1:]))
 return bySpin
grid=hints()
for i,row in enumerate(lines('data/verified.txt')):
 if len(sys.argv)>1 and i not in map(int,sys.argv[1:]):continue
 l,r,g,budget=map(int,row.split())
 total=151*(R(r)/10**6)**3+R('1e-12');edge=0
 for x,y,opts in grid[l,r]:
  need(x==edge<y,'partition');edge=y
  total+=panel(l,r,x,y,opts)
 cost=hi(total/(2*pi*pi))
 print(l,r,cost.str(20),'budget',budget,flush=True)
 need(edge==200000000 and cost*100000<budget,'loss')
print('loss PASS')
