from fractions import Fraction as Q
import re,sys,collections as c,hashlib
if not __debug__: raise SystemExit('Assembly requires Python assertions')
from narrow import work
from vertical import cells,left,low
def nums(s):return tuple(map(int,s.split()))
def say(*args):print(*args,file=sys.stderr)
def val(t,side=1):
 a,_,r=t.strip('[]').partition(' +/- ')
 return Q(a)+side*Q(r or '0')
def values(z,side=1):return [val(t,side)for t in re.findall(r'\[[^\]]+\]|\S+',z)]
def read(name,prec=256,task=None):
 task=task or name
 path='data/'+task+'.txt'
 buf=open(path,'rb').read()
 rows=list(map(nums,buf.decode().splitlines()));used=set()
 lines=open('logs/'+name+'.log').read()
 assert hashlib.sha256(buf).hexdigest()+'  '+path in lines
 for l in lines.splitlines():
  if not l.startswith('ROW '+str(prec)+' '):continue
  head,*rest=l.split(' : ')
  _,i,*row=nums(head[4:])
  assert 0<=i<len(rows) and i not in used and tuple(row)==rows[i]
  used.add(i)
  if 'ERROR' not in l:yield tuple(row),rest
 assert len(used)==len(rows),(name,len(used),len(rows))
def gain():
 for prec in (256,512):
  costs=[[Q(0)]*192 for _ in range(8)]
  jobs=c.defaultdict(list)
  for row,(v,) in read('sector',prec,'gain'):
   m,l,lo,hi,*_,a,b,h=row
   assert 2<=m<=60 and l==m and a==3740000 and b==4280000
   jobs[m].append((lo,hi))
   y=values(v,-1)[5:];assert len(y)==8*193
   for j in range(8):
    for i in range(192):costs[j][i]+=y[j*193+i+1]
  assert set(jobs)==set(range(2,61))
  for m in jobs:
   end=-10000
   for a,b in sorted(jobs[m]):assert end<=a<b;end=b
  floors=[min(row)*10**6//1 for row in costs]
  say('gain',prec,floors)
  assert all(f>=t for f,t in zip(floors,[1244000,1350000,1459000,1572000,1686000,1802000,1921000,2043000]))
def vertical():
 V=c.defaultdict(Q)
 for p in (256,512):
  seen=set()
  for (s,a,b,l,h,*r),(v,) in read('vertical',p):
   assert r==low+list(map(left,range(1,13)))
   assert (s,a,b,l,h) not in seen;seen.add((s,a,b,l,h))
   u=values(v);assert len(u)==5 and min(u)>=0
   V[s,a,b,p]+=sum(u)
  assert seen=={(s,a,b,l,h)for s in(1,2)for a,b in cells()for l,h in zip([0,40,120,240,480,1000],[40,120,240,480,1000,2000])}
 return V
def direct(names):
 D=c.defaultdict(list)
 for name in names:
  for (a,b,M,L,lo,hi,n,r,f,mesh,step,pan),(_,y) in read(name,512 if name.endswith('-B')else 256):
   assert (b-a)%step==0 and 170<=hi<=290
   if lo>-(left(M)if M<=12 else 290):continue
   v=nums(y);assert len(v)==(b-a)//step and min(v)>=0
   D[M,(L-M)//2].append((a,b,step,v,hi))
 return D
def contour(names):
 raw={};extra=c.defaultdict(dict)
 for name in names:
  for (a,b,M,F,k,K,n,N,T),(v,) in read(name,512 if name.endswith('-B')else 256):
   q=values(v)[0];assert q>=0
   if k==0 and K<0:q*=Q(9*M+1,9*M)
   key=(a,b,M,F,k,K,T)
   box=extra[a,b,k,K,T] if name in ('extra-B','refine-B') else raw
   assert key not in box;box[key]=q
 Z=c.defaultdict(dict);intervals=set()
 for key,q in raw.items():
  a,b,M,F,k,K,T=key;assert 26<=T<=58 and K in (-1,k)
  intervals.add((a,b))
  alt=extra[a,b,k,K,T]
  if key in alt:q=min(q,alt[key])
  elif F and all((a,b,i,i,k,K,T)in alt for i in range(M,F+1,2)):
   q=min(q,sum(alt[a,b,i,i,k,K,T]for i in range(M,F+1,2)))
  assert (F and M<=F<=4000 and not (F-M)%2)or (not F and M in(4001,4002) and k==0 and K<0 and T==58)
  Z[a,b,2-M%2][M,F,k,K,T]=q
 return Z,sorted(intervals)
def ceil(x):return -((-x*10**12)//1)
def block(l,h,s,Z,intervals,V,D):
 keys=[(i,k)for i in range(14-(s%2)-12,549,2)for k in range(work(i))]
 fees={};cuts={};extra={}
 for i,k in keys+[(i,0)for i in range(550-s%2,709,2)]:
  options=[(max(v[(l-a)//step:(h-a-1)//step+1]),hi)for a,b,step,v,hi in D[i,k] if a<=l<h<=b]
  if i<=548:
   assert options,(l,h,i,k)
   fees[i,k],cuts[i,k]=min(options)
  elif options:extra[i]=min(options)
 vertical=max(q for (j,a,b,p),q in V.items() if s==j and a<h and b>l)
 grouped=[];limits={};end=l
 for a,b in intervals:
  if a>=h or b<=l:continue
  assert a<=end;end=b;total=Q();partition=c.defaultdict(list)
  for (M,F,k,K,T),q in Z[a,b,s].items():
   assert M>=13 and M%2==s%2
   if F:
    for i in range(M,F+1,2):
     partition[i].append((k,K))
     limits[i]=min(limits.get(i,58),T)
   else:partition[M].append((k,K))
   if F and M>=549 and F<=708 and k==K==0 and all(i in extra for i in range(M,F+1,2)):
    directcharge=Q(sum(extra[i][0]for i in range(M,F+1,2)),10**12)
    if directcharge<q:
     q=directcharge
     for i in range(M,F+1,2):cuts[i,0]=extra[i][1]
   total+=q
  assert set(partition)==set(range(14-s%2,4003,2))
  for i,t in partition.items():
   t.sort();j=work(i)
   assert t==[(k,k)for k in range(j,t[-1][0])]+[(t[-1][0],-1)] and t[-1][0]>=j,(i,t)
  grouped.append(total)
 assert end>=h
 return [sum(fees.values()),ceil(max(grouped)),ceil(vertical)],tuple(sorted(cuts.items())),tuple(sorted(limits.items()))
if __name__=='__main__':
 east='east' in sys.argv
 gain()
 V=vertical()
 D=direct(['part1-A','part2-A','part3-A','low-A','high-A','fix-A','short-B']+([] if east else ['next-A','extend-A']))
 Z,I=contour(['g0-A','follow-A','extra-B']+([]if east else ['rim-A','refine-B']))
 menus={};rows=[]
 for l in range(3740,4000 if east else 4280,20):
  row=[l]
  for s in (1,2):
   fees,cuts,limits=block(l,l+20,s,Z,I,V,D)
   j=menus.setdefault((s,cuts,limits),len(menus))
   row.extend([j]+fees)
  say(l,*(round(x/1e12,6)for x in row[2:5]+row[6:]),'before tails',round((sum(row[2:5])*3+sum(row[6:]))/1e12,6))
  rows.append(row)
 print(len(menus))
 for s,cuts,limits in menus:
  print(s,len(cuts),len(limits))
  for (M,k),t in cuts:print(M,M+2*k,t)
  for M,T in limits:print(M,T)
 print(len(rows))
 for r in rows:print(*r)
