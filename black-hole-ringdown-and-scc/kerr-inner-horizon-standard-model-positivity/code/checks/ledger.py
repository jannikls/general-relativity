"""Reconstruct witnesses from files and domains. Does not use any target Python modules."""
from fractions import Fraction as Q
from collections import defaultdict
import re,sys,hashlib,csv
from pathlib import Path
from flint import arb as A,ctx
if not __debug__:raise SystemExit('assertions needed')
ctx.prec=336
def vals(line):return tuple(map(int,line.split()))
def take(name,p,task=None):
 f=Path('data')/((task or name)+'.txt')
 txt=Path('logs',name+'.log').read_text()
 assert hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f) in txt
 todo=dict(enumerate(map(vals,f.read_text().splitlines())))
 print('READ',name,p,len(todo))
 for row in txt.splitlines():
  if row.startswith('ROW '+str(p)+' '):
   h,*rest=row.split(' : ')
   _,i,*args=vals(h[4:])
   assert i in todo and list(todo.pop(i))==args and 'ERROR' not in row
   yield args,rest
 assert not todo
def balls(s,sign=1):
 for v in re.findall(r'\[[^]]+\]|\S+',s):
  m,_,r=v.strip('[]').partition(' +/- ')
  assert Q(r or '0')>=0
  yield Q(m)+sign*Q(r or '0')
def tiles(cells,low,high):
 end=low
 for l,r in sorted(cells):
  assert l<=end and r>l,(end,l,r)
  end=max(end,r)
 assert end>=high
def rows(f):
 return [tuple(map(int,re.findall('[0-9]+',s))) for s in Path('lean',f+'.lean').read_text().splitlines() if s.startswith('  ⟨') and s[3].isdigit()][:8]
g=rows('Bridge')
for i,j in zip(g,rows('Joined'),strict=True):
 assert i[0]==max(7480000,j[0]) and i[1]==j[1] and i[3:7]==j[3:7] and i[2]-sum(i[3:7])==i[7]
for a,b,tag,top in [(3740000,4280000,'sector',60),(4000000,4280000,'credit',120)]:
 for p in (256,512):
  arr=[[Q(0) for i in range(192)]for j in range(8)]
  modes=defaultdict(list)
  for (m,L,l,r,_,_,_,_,x,y,_),(raw,) in take(tag,p,'gain' if tag=='sector' else tag):
   assert m==L and x==a and y==b and l<r
   modes[m].append((l,r))
   v=list(balls(raw,-1))[5:]
   assert len(v)==8*193
   for j in range(8):
    assert v[j*193]==0
    for k in range(192):arr[j][k]+=v[j*193+1+k]
  assert sorted(modes)==list(range(2,top+1))
  for m,R in modes.items():
   last=-1000
   for l,r in sorted(R):assert last<=l;last=r
  print('argmins',[r.index(min(r))for r in arr],'floors',[int(min(r)*10**6)for r in arr])
  for l,r,c,*_ in g:
   if (l>=8000000)!=(top==120):continue
   intervals=[(2*a+(b-a)*j//4,2*a+(b-a)*(j+1)//4) for j in range(8) if min(arr[j])*10**6>=c]
   tiles([(max(l,x),min(r,y))for x,y in intervals if x<r and y>l],l,r)
def spin(z):return 2*z/(1+z*z)
start=spin(Q(107,25))
assert start==Q(2675,6037) and spin(Q(24,5))==Q(240,601)
c1=[];c3=[]
for l,r,credit,d,h,f,t,net in g:
 assert spin(Q(r,2000000))==start
 start=spin(Q(l,2000000))
 p,w=(628000,267000) if l>=8000000 else (334000,143000)
 c1.append(net-p-w);c3.append(net-p-3*w)
print('bridge end',start,'floors',min(c1),min(c3))
assert (start,min(c1),min(c3))==(Q(18700,37469),553387,267387)
with open(Path(sys.argv[1])/'data/cover.csv') as f:cover=list(csv.reader(f))[1:]
assert len(cover)==274
for id,r in enumerate(cover,1):
 assert Q(r[4])==start==spin(Q(int(r[3]),1000)) and int(r[6])==(id<274)
 start=Q(r[5]); assert start==spin(Q(int(r[2]),1000)) and start>Q(r[4])
 G,P,W,band,p,one,three=map(int,r[10:])
 assert (G+p-P-W,G+p-P-3*W)==(one,three)
 if id>270:
  kap=(Q(int(r[3]),1000)**2-1)/4
  assert kap**2*int(r[9])*1000<=int(r[8]) and kap**2*p*1000<=band
  assert int(r[8])+band>=111411 and int(r[7])-P-3*W>=6442 and int(r[7])-P-W>=7572
 c1.append(one);c3.append(three)
assert (start,min(c1),min(c3))==(1,10339,9387)
print('joined ends at 1 open, cap joint nano floor 111411, floors and controlling inherited rows',min(c1),min(c3),c1.index(min(c1))-7,c3.index(min(c3))-7)
# Use the closure menus as additional proposed witnesses. Never trust their indices or cutoffs.
it=iter(Path('data/closure.txt').read_text().splitlines());menus=[]
pi=A.pi()
def H(t,G):return A('1.005')*A('.123')*G*t*(-2*pi*t).exp()/(2*pi-3/t)
assert (1+A('4.28')**2)/(16*pi**2)<A('.123')
k=A('.235')*((A('1.88')/(A('.9')*A('.306'))).log()-1)-A('.9')*A('.306')/4
assert k>A('.14')
# Independently relax the exterior remainders: J<.125, allow two million modes and larger ratios.
u=A('1.001')
rem=(A('.125')*2*2000000*200*3400**4*2*14*(-28*pi).exp()/5+
 A('.125')*3000*1000*200*2000**4*40*2001*A(-140).exp()/(1-u**7*A('-.14').exp())+
 A('.125')*3000*200*4000**4*2*21*(-42*pi).exp()/5/(1-u**6*(A('-.042')*pi).exp()))
print('relaxed exterior',rem.str(15)); assert rem<A('1e-14')
for _ in range(int(next(it))):
 j,n,k=vals(next(it)); direct={};group={};T=A('1e-14')
 for h in range(n):
  M,L,r=vals(next(it))
  assert M%2==L%2==j%2 and 0<M<=708 and L>=M and (M,L) not in direct and 170<=r<=290
  direct[M,L]=r
  m,l=A(M)/2,A(L)/2
  for t in (A('2.90'),A(r)/100):
   c=m+A('2.2')*t; b=(c+1)**2/2+l+1
   cap=pi*b+2*(l*(l+1)+2*b+1).sqrt()
   if m>1:cap=min(cap,(l*(l+1)+c*c+2*c)/(m-1))
   T+=H(t,cap)
 for h in range(k+1):
  M,r=vals(next(it)) if h<k else (4000+j,58)
  assert M==12+j+2*h and 26<=r<=58
  group[M]=r
  m=A(M)/2;t=A(r)/10;c=1+A('2.2')*t/m
  cap=(100+10/m+c*c+2*c/m)/(1-1/m)
  fee=2*H(t,10*cap*m*m)
  if h==k:
   ratio=(1+1/m)**3*(-2*pi*t/m).exp();assert ratio<1
   fee/=1-ratio
  T+=fee
 print('menu',len(menus),j,n,k,T.str(14))
 menus.append((j,direct,group,T))
assert int(next(it))==27
D=defaultdict(list);V=defaultdict(dict);base=defaultdict(dict);alt={}
for name in 'part1-A part2-A part3-A low-A high-A fix-A next-A extend-A short-B'.split():
 for r,(model,o) in take(name,512 if name.endswith('-B') else 256):
  a,b,M,L,lo,hi,_,_,_,_,step,np=r
  assert M>0 and L>=M and (L-M)%2==0 and 170<=hi<=290
  row=vals(o); assert min(row)>=0 and len(row)*step==b-a and np>0
  if lo<=-(22*M+3 if M<=12 else 290):
   D[M,L].append((a,b,step,row,hi))
for p in (256,512):
 for (j,a,b,l,h,*r),(s,) in take('vertical',p):
  assert r==list(range(22,56,3))+list(range(25,268,22))
  v=list(balls(s)); assert min(v)>=0 and len(v)==5
  assert (l,h) not in V[p,j,a,b]
  V[p,j,a,b][l,h]=sum(v)
for name in 'g0-A follow-A rim-A refine-B extra-B'.split():
 for (a,b,M,F,k,K,_,_,t),(s,) in take(name,512 if name.endswith('-B') else 256):
  fee=next(balls(s)); assert fee>=0
  assert M>=13 and (F==0 or (M<=F<=4000 and not (F-M)%2)) and K in (k,-1)
  if k==0 and K<0:fee*=Q(9*M+1,9*M)
  key=(a,b,M,F,k,K,t)
  tab=alt if name.endswith('-B') else base[a,b,2-M%2]
  assert key not in tab
  tab[key]=fee
def money(x):return -((-x*10**12)//1)
for left in range(3740,4280,20):
 right=left+20;line=vals(next(it));assert line[0]==left and len(line)==9
 costs=[]
 for j in [1,2]:
  index,d,g,v=line[4*j-3:4*j+1];assert 0<=index<len(menus)
  sj,dirs,lim,tail=menus[index];assert j==sj
  # Only accept a direct row if it covers the entire z cell and both specified t edges.
  direct={}
  for (m,L),cut in dirs.items():
   direct[m,L]=min(max(r[i] for i in range(len(r)) if a+step*i<right and a+step*(i+1)>left)
    for a,b,step,r,hi in D[m,L] if a<=left and b>=right and hi>=cut)
  assert sum(q for (m,L),q in direct.items() if m<=548)==d
  for m in range(j,13,2):
   assert all((m,m+2*k)in dirs for k in range(20+3*m))
  for p in (256,512):
   good=[]
   for (pp,s,a,b),strip in V.items():
    if (p,j)==(pp,s) and a<right and b>left:
     tiles(strip.keys(),0,2000)
     if money(sum(strip.values()))<=v:good.append((a,b))
   tiles(good,left,right)
  good=[]
  for (a,b,s),blocks in base.items():
   if s!=j or a>=right or b<=left:continue
   total=0;fixed=defaultdict(set);opens={};last=0
   for key,q in blocks.items():
    _,_,M,F,k,K,t=key
    if not F:
     assert M==4000+j and (k,K,t)==(0,-1,58)
     last+=1
    else:
     ms=range(M,F+1,2)
     for m in ms:
      assert lim[m]<=t
      if K<0:opens[m]=k
      else:fixed[m].add(k)
     singles=[alt.get((a,b,m,m,k,K,t)) for m in ms]
     if None not in singles:q=min(q,sum(singles))
     if k==K==0 and M>=549 and all((m,m)in direct for m in ms):
      q=min(q,Q(sum(direct[m,m] for m in ms),10**12))
    total+=min(q,alt.get(key,q))
   assert last==1
   for m in range(12+j,4001,2):
    assert all(k in fixed[m] or (m<=548 and (m,m+2*k)in direct) for k in range(opens[m]))
   if money(total)<=g:good.append((a,b))
  tiles(good,left,right)
  cost=tail+A(d+g+v)/10**12
  budget=([143,334] if left<4000 else [267,628])[j-1]
  assert cost*1000<budget
  costs.append(cost)
 w,p=costs
 print('closed',left,*[x.str(13) for x in (w,p,w+p,3*w+p)])
assert next(it,None)==None
print('ALL 54 CHARGES COVERED')
