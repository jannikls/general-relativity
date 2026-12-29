"""Rational audit of the actual cover, independent of input ordering."""
from stokes import Q,mp,real,bounds,Path,cert,re,reject
from collections import Counter,defaultdict
p=cert.parent/'geometry';q=cert.parents[1]/'shot'
data=q/'records'
seeds=[Q(x) for path in (p,q) for x in re.findall(r'A\("(\d{1,2}\.\d{70,})"\)',(path/'shoot.hpp').read_text())]
assert len(seeds)==3
seeds.sort()
def pieces(x,y,n):
 return [(x+(y-x)*Q(j,n),x+(y-x)*Q(j+1,n)) for j in range(n)]
def close(s):
 return [z for j in range(14) for u,v in [(s-Q(10,10**(j+1)),s-Q(1,10**(j+1))),(s+Q(1,10**(j+1)),s+Q(10,10**(j+1)))] for z in pieces(u,v,8)]
a,b,d=seeds
older=pieces(1,a-1,60)+close(a)+pieces(a+1,b-1,160)+close(b)+pieces(b+1,21,120)+pieces(21,Q(581,20),224)
newer=close(d)+pieces(d+1,45,448)
def contains(code,x):
 l,r=bounds(code)
 return l<=x<=r
def partition(boxes,rows):
 byroot=defaultdict(list)
 count=Counter()
 for kind,idx,tag,left,right,when,test in rows:
  assert kind in ('fall','tail','leaf')
  k=int(idx)
  assert 0<=k<len(boxes) and re.fullmatch('1[01]*',tag)
  x,y=boxes[k]
  u=2**(len(tag)-1);j=int(tag,2)-u
  lo=x+(y-x)*Q(j,u);hi=x+(y-x)*Q(j+1,u)
  assert contains(left,lo) and contains(right,hi)
  assert bounds(when)[0]>0 and bounds(when)[1]<=48
  assert bounds(test)[1]<-Q(1,10**(22 if kind=='tail' else 18))
  byroot[k].append((lo,hi));count[kind]+=1
 for k,(lo,hi) in enumerate(boxes):
  x=lo
  for y,z in sorted(byroot[k]):
   assert x==y and z>y
   x=z
  assert x==hi
 return count
def probes(tag,f):
 try:f()
 except AssertionError:print('REJECT',tag)
 else:raise AssertionError(tag)
def cover():
 rows=[x.split() for x in (p/'leaves.tsv').read_text().splitlines()]
 new=[l.split() for j in range(32) for l in (data/f's{j}.tsv').read_text().splitlines()[1:]]
 assert len(older)==1012 and len(newer)==672
 print('old',partition(older,rows),'new',partition(newer,new))
 def filled(top,span):
  x=Q(1)
  for y,z in sorted(older+newer+[(s-span,s+span) for s in seeds]):
   if y>x:return False
   x=max(x,z)
  return x>=top
 zone=Q(1,10**14)
 assert filled(45,zone)
 assert 2*zone+Q(1,10**76)<3*zone
 # Do not use any of the ten bridge intervals for this continuity test.
 reject('45+10^-30 uncovered',filled(45+Q(1,10**30),zone))
 reject('window half-width lost',filled(45,zone/2))
 probes('deleted exterior leaf',lambda:partition(newer,new[:-1]))
 probes('duplicated interior leaf',lambda:partition(older,rows+[rows[127]]))
 for typ in ['tail','fall']:
  j=next(k for k,l in enumerate(new) if l[0]==typ)
  clone=new.copy();clone[j]=new[j][:-1]+['[-100000,0]e-28']
  probes('non-strict '+typ,lambda:partition(newer,clone))
 def barrier(cap):
  return 8*(2*mp.sqrt(2)-mp.mpf(1)/8)**2/(9*cap**2)
 assert barrier(45)>mp.mpf('.002')
 print('4E return lower bound at 45',mp.nstr(barrier(45),20))
 reject('same energy test at 60',barrier(60)>mp.mpf('.002'))
 # The Green estimate on the positive tail has to fit the signed margin.
 assert Q(2,48**2)*Q(2,10**19)**3<Q(1,10**59)
 reject('old Robin budget at enlarged U',Q(2,48**2)*Q(2,10**19)**3<Q(1,10**60))
def columns():
 lines=(p/'columns.tsv').read_text().splitlines()+[s for j in range(32) for s in (data/f'g{j}.tsv').read_text().splitlines()[1:]]
 heights=[bounds(re.search(f'^P{i} (.*)$',((p/'bounds.txt') if i<2 else data/'a2.tsv').read_text(),re.M)[1])[1] for i in range(3)]
 def scan(lines):
  r=Q(1,65536);G=pieces(0,r,32)
  for j in range(13):G+=pieces(r*2**j,r*2**(j+1),32)
  G+=pieces(Q(1,8),Q(1,2),96)+pieces(Q(1,2),2,96)+pieces(2,16,224)+[(16,16+Q(1,16))]
  assert len(G)==865
  found={}
  for l in lines:
   label,i,k,x,h,steps,v,a,u,w=l.split()
   i,k=int(i),int(k);X,Y=G[k]
   assert label=='column' and contains(x,X) and contains(h,Y-X)
   assert int(steps)>0 and bounds(v)[0]>heights[i]-(r if X<r else 0)
   assert bounds(a)[1]<Q(19,20) and bounds(u)[1]<10**7 and bounds(w)[1]<10**14
   found[i,k]=(X-(Y-X)/2,X+(Y-X)/2)
  assert len(found)==len(lines)==2595
  for i in range(3):
   for j in range(864):assert found[i,j][1]>=found[i,j+1][0]
 scan(lines)
 print('3 x 865 strip rectangles, margins, heights and ratios')
 probes('missing third corner column',lambda:scan(lines[:1730]+lines[1731:]))
 r=mp.mpf(1)/32768
 assert 4/mp.mpf('.08')+2*r+(3*mp.sqrt(2)+400*r)*400**2*r<72
 assert 153+2*72<400 and 3*mp.mpf('1e-5')>4*mp.mpf('1e-6')*mp.exp(2*(1+mp.mpf('1e-8')))
def shoot():
 def fields(i):
  lines=Path(f'profile-{i}.txt').read_text().splitlines()
  assert lines[4].startswith('match 67 ')
  return [list(map(mp.mpf,s.split()[1:])) for s in lines[4:]]
 f=fields(1);g=fields(2)
 assert abs(f[-1][-1]-g[-1][-1])<mp.mpf('1e-86')
 for u,v in zip(f[:-1],g[:-1]):
  assert len(u)==len(v)
  for x,y in zip(u,v):assert abs(x-y)<mp.mpf('1e-86')*(1+abs(y))
 _,shot,res=g[0]
 assert abs(shot-real(d))<mp.mpf('5e-77')
 assert abs(res)<mp.mpf('1e-100')
 assert g[1][0]==g[2][0]==2 and all(-1e6<v<-1e5 for v in g[1][-2:])
 assert 0<g[2][1]<mp.mpf('2e-19') and g[3][-1]>mp.mpf('1e-59') and g[4][-1]<0
 lo,hi=bounds((data/'a2.tsv').read_text().split()[1])
 assert real(lo)<g[-1][-1]<real(hi)
 print('shot two',mp.nstr(shot,95))
 print('P2',mp.nstr(g[-1][-1],85))
 print('variation at 18',*[mp.nstr(x,20) for x in g[1][-2:]])
 print('signed perturbations at 48',*[mp.nstr(row[-1],18) for row in g[3:5]])
 reject('old U cutoff',g[2][1]<mp.mpf('1e-19'))
 reject('small amplitude alone rules out profile',abs(g[2][2])>abs(g[2][1])**3/48**2)
if __name__=='__main__':cover();columns();shoot()
