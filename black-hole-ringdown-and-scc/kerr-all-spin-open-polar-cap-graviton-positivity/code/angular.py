"""Fresh gain derivation for all cells. Only prefix LENGTHS are read from the
integration logs. Gap edges, spin joins and window intersections use rationals.
No plan generator, optimizer or reported subintegral is used as a bound.
"""
from pathlib import Path
from fractions import Fraction as F
import bisect
from flint import arb as A,ctx
from collections import defaultdict
ctx.prec=384
def test(b,x):
 if not b: raise ArithmeticError(x)
def ball(q):return A(q.numerator)/q.denominator
def rows(s):return Path(s).read_text().splitlines()
def table(s):return [tuple(map(int,t.split())) for t in rows(s)]
Y=1-(A(1)/4).cos()
U=10**6
mesh=defaultdict(list)
for k,x,y,p,n in table('logs/alpha/gaps512.txt'):
 test(p==1 and y>x and n>=k+5,(k,x))
 mesh[k].append((F(x,1000),F(y,1000)))
def offset(r,e):
 # upper error of angular mean divided by c, r=k/c, e=1/c
 return F(201,100)*((r+e)*e+r**3/2)+F(9,250)*r*r
def noise2(r,e):
 return 3*F(137,400)**2*(r+e)**3*(r+3*e)
def gap(k,a,b):
 seg=mesh[k]
 w=bisect.bisect_right(seg,(a,F(10**20)))-1
 test(w>=0,(k,a))
 answer=F(100)
 while a<b:
  while seg[w][1]<=a: w+=1
  start,end=seg[w];test(start<=a<end,(k,a,b,w));end=min(end,b)
  cost=a*offset(k/a,1/a)
  dist=6*a-F(14,5)*start-5-F(3,4)*k*k/a-cost-(2*k+8)*(end-start)
  test(dist>0,(k,a,end,dist));answer=min(answer,dist/end)
  a=end; w+=1
 return answer
values=[]
for n in (256,512):
 lines=rows('data/gain%d.txt'%n);values.append([F(s.split()[1]) for s in lines])
 test([int(s.split()[0]) for s in lines]==list(range(1282)),n)
if Path('unshared').exists():
 for n in (256,512):
  lines=rows('unshared/gain%d.txt'%n)
  test([int(s.split()[0]) for s in lines]==list(range(1282)),n)
  values.append([F(s.split()[1]) for s in lines])
print('Using minimum of',len(values),'tables')
boxes=table('data/gain.rows')
test(len(boxes)==1282,'length')
cand=defaultdict(list)
for h,tile in enumerate(boxes):
 l,r,x,y,b,e,low,hi,i=tile
 val=min(v[h] for v in values)-F(1,10**8)
 cand[x,y].append((l,r,b,e,low,hi,i,val))
def trial(left,right,x,y,count):
 if count==0:return A(0)
 e=F(right,x); D=[]; X=[]; cdf=[]
 test(e<=F(1,6) and U*x>=48*right**2,'exterior')
 choices=[row[2:] for row in cand[x,y] if row[0]<=left and right<=row[1]]
 half=Y*(2*y+right+ball(F(3*right**2,4*x)))
 if left:
  mean=Y*(ball(F(2*y,left)+1+3*e/4)); prob=(-mean).exp(); mass=A(0)
 end=0
 for k in range(count):
  if left:
   r=k*e;test(2*r<=1 and (k<=40 or 400*r<=111),'trial domain')
   g=gap(k,F(x,right),F(y,left))
   lo=k*left;hi=k*right; intervals=[]
   for b,t,m,M,j,v in choices:
    if j and j!=k:continue
    a=max(lo,b+j*left);d=min(hi,t+j*right)
    if a>d:continue
    if (b==t==0) and j!=k:continue
    s=F(d,x)
    if -m>x*(offset(s,e)+noise2(s,e)/g) and M>x*offset(s,e):
     intervals.append((a,d,v))
   costs=[]
   while True:
    opt=[(b,v) for a,b,v in intervals if a<=lo<=b and (b>lo or lo==hi)]
    test(bool(opt),(k,left,x,lo,hi))
    lo,price=max(opt);costs.append(price)
    if lo==hi:break
   floor=min(costs); mass+=prob;cdf.append(mass.lower());prob*=mean/(k+1)
   margin=offset(r,e)
  else:
   a,t,m,M,j,floor=choices[k]
   test(a==end<t and j==0 and 400*t<=111*x,'slabs')
   end=t; r=F(t,x);margin=F(min(-m,M),x);g=margin-offset(r,e);test(g>0,g)
   tail=A(1)
   if half<t:
    rate=(t*(t/half).log()-t+half)/right
    tail=((-rate).exp()*min(A(1),(1/((2*A.pi()*t/right).sqrt()*(1-half/t))).upper())).upper()
   cdf.append(1-tail)
  test(floor>0 and 3*(e+r)+3*r*r/4+margin<6 and r+2*e<1 and (r+2*e)*F(right,U)**2<F(3,250),(left,x,k))
  D.append(min(floor,D[-1]) if D else floor)
  scale=4+5*e/4+3*r+3*r*r/4+offset(r,e)
  X.append(D[-1]*noise2(r,e)*(1+scale/g)**2)
 # Abel transform for both cases and exact square of the maximum projection error
 gross=sum((ball(a-b)*P for a,b,P in zip(D,D[1:]+[F(0)],cdf)),A(0))
 s=ball(1-r).sqrt();slope=Y/(2*s);E=ball(e)
 b0=Y*(2+E+3*E**2/4)
 f1=(1+slope)**2*b0*(b0+5*E)
 f2=(Y*(3-2*s+3*E/4))**2*E*(b0+4*E)
 charge=slope*slope.exp()+b0/(2*(1+s))+2*(f1+f2)/(1+s)**4
 trialmass=gross-ball(D[0])*charge
 squared=ball(max(X)*(F(1,2)+F(1183,10000)*e)/4)
 test(trialmass>squared,(left,x))
 return (trialmass.sqrt()-squared.sqrt())**2
instructions=defaultdict(list)
for line in rows('logs/alpha/gains512.log'):
 tag,a,x,y,n,_=line.split(maxsplit=5)
 if tag=='u':instructions[int(a)].append(tuple(map(int,(x,y,n))))
for l,h,g,d in table('data/verified.txt'):
 last=120000; val=A(0)
 for x,y,n in instructions[l]:
  test(last==x<y,'partition');last=y
  val+=trial(l,h,x,y,n)*(y*y-x*x)
 net=val/(4*U**2*A.pi()**2)
 test(last==2*U and net*100000>g,(l,g,net))
 print(l,h,net.str(19),'floor',g,'PASS',flush=True)
