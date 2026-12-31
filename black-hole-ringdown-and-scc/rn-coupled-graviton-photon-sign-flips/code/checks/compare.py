from pathlib import Path
from fractions import Fraction as F
import re,sys
from budgets import cases,begin
from flint import arb,ctx
ctx.prec=620
def ball(s):
 a,b=s.strip()[1:-1].split('+/-')
 return F(a.strip() or '0'),F(b.strip())
def pairs(s):
 return list(map(ball,re.findall(r'\[[^]]+\]',s)))
def ff(a):return '%.12e'%float(a)
def dct(lines):
 out={}
 for line in lines:
  if line.startswith('Q'):continue
  q,n,p,*v=line.split('\t')
  assert (q,p) not in out and len(v)==10
  assert all(arb(x)>0 for x in v)
  assert arb(v[7]).overlaps(sum(arb(x) for x in v[4:7]))
  assert int(p) in (256,512)
  out[q,p]=(int(n),arb(v[7]),arb(v[-1]),sum(ball(v[7])))
 return out
allcases=dict([s.split() for s in (Path('src/charges.txt').read_text()+Path('src/more.txt').read_text()).splitlines()])
def receive():
 fresh={}
 for h in ['seriesB','seriesC','seriesA']:
  raw=Path('checks/'+h+'.raw').read_text()
  for f,s in re.findall(r'^@ (.*)\n([^@]+)',raw,re.M):
   if f in ['tails','add','moments','extras']:
    loc={'tails':h+'.tsv','add':'additional/'+h+'.tsv','moments':'moments-'+h+'.log','extras':'extras.tsv'}[f]
    orig=Path('data',loc).read_text()
    if f=='tails':orig=orig.split('\n',1)[1]
    if f=='moments':
     for i,line in enumerate(s.splitlines()):
      a=re.findall(r'\[[^]]+\]',line)
      assert len(a)==4 and int(line.split()[0])==256*(i+1)
      for u,v in zip(a,[1/arb(504),1/arb(480),1/arb(264),-59/(5544*arb.pi()**2)]):
       assert arb(u).overlaps(v)
    else:
     got=dct(s.splitlines());old=dct(orig.splitlines())
     assert got.keys()==old.keys()
     for k,(n,c,d,_) in got.items():
      assert n==int(allcases[k[0]]) and old[k][0]==n and d.overlaps(old[k][2]) and c<arb('1e-18')
    print(h,f,len(s.splitlines()),'identical',s==orig)
    fresh[loc]=s
   else:
    assert f not in fresh
    fresh[f]=s
 return fresh
fresh=receive()
orig={p.name:p.read_text() for p in Path('data').glob('*/*.log')}
assert set(orig)=={f for f in fresh if '/' not in f and (f[0]=='0' or f.startswith('edge-'))}
for pre in ['edge','0.']:
 names=[f for f in orig if f.startswith(pre)]
 print(pre,len(names),'files',sum(len(orig[f].splitlines()) for f in names),'rows',sum(orig[f]==fresh[f] for f in names),'files identical')
 diff=0
 for f in names:
  o=orig[f].splitlines();g=fresh[f].splitlines()
  assert len(o)==len(g)
  for a,b in zip(o,g):
   if a!=b:diff+=1
   assert a.split('[')[0]==b.split('[')[0],(a,b)
   if pre=='0.':
    (x,u),=pairs(a);(y,v),=pairs(b)
    assert abs(x-y)<=u+v,(f,a,b)
 print('changed rows',diff)
tail=dct((Path('data/seriesC.tsv').read_text()+Path('data/extras.tsv').read_text()).splitlines())
live=dct((fresh['seriesC.tsv']+fresh['extras.tsv']).splitlines())
other={};newedges={}
for s in Path('checks/budgets.raw').read_text().splitlines():
 f,q,*v=s.split()
 if f=='angular':
  c=sum(pairs(s)[3]);other[q]=c
  assert c<tail[q,'256'][3] and arb(s.split(' UV ')[1]).overlaps(tail[q,'256'][2])
 elif f=='edge':
  key=tuple(map(int,v[:2]))
  newedges.setdefault(q,{})[key]=int(v[2]),sum(sum(a) for a in pairs(s))
assert len(other)==15
def modekeys(q,n):
 return {(l,t) for l in range(n) for t in ([0] if q.startswith('0.965') else [] if l==0 else [1] if l==1 else [1,2])}
def get(q,src,ang):
 N,last,Fmax=cases[q];modes=modekeys(q,N);stop=10+Fmax.bit_length()-1
 edge=src['edge-'+q+'.log']
 seen=set();num={};cost=0;skips=[]
 for s in edge.splitlines():
  u,l,t,j=s.split()[:4];l,t,j=map(int,(l,t,j));k=(l,t)
  assert u==q and k in modes and k not in seen and j==(99 if l>last else begin(q,l)) and j==newedges[q][k][0]
  seen.add(k)
  assert len(pairs(s))==2 and all(a>b>=0 for a,b in pairs(s))
  cost+=sum(sum(a) for a in pairs(s))
  if j==99:continue
  lines=src[f'{q}-{l}-{t}.log'].splitlines()
  first={(2,2):0,(3,2):2}.get(k,j) if q=='0.992' else j
  assert len(lines)==stop-first
  for i,s in enumerate(lines,first):
   u,g,w,p,r,jj,degree=s.split()[:7]
   prec=256 if (q=='0.992' and l==5 or q.startswith('0.987') or t==0 and l<7) else 512
   assert (u,int(g),int(w),int(p),F(r),int(jj))==(q,l,t,prec,F(1,1024),i)
   assert 0<int(degree)<=2500 and int(degree)%8==0
   if i<j:skips.append((l,t,i));continue
   (num[l,t,i],)=pairs(s)
 assert seen==modes==newedges[q].keys() and ang[q,'256'][0]==N
 val=sum(a for a,r in num.values())
 rad=sum(r for a,r in num.values())
 return val,rad,cost,ang[q,'256'][3],num,skips
vals={}
for fn in ['reciprocal','refine']:
 for row in Path('checks/'+fn+'.raw').read_text().splitlines():
  q,l,t,i,n,*vs=row.split()
  key=q,int(n),int(l),int(t),int(i)
  assert key not in vals
  vals[key]=tuple(map(F,vs))
assert len(vals)==3*885
docs=['-7.52e-6 -6.48e-6','7.74e-7 7.86e-7','-2.716e-11 -2.714e-11','-1.75e-14 -1.65e-14','1.97e-14 2.03e-14','4.34e-18 5.66e-18','-4.52e-18 -3.48e-18','2.56e-14 2.64e-14','-2.75e-14 -2.65e-14']
count=0
for q,ends in zip(cases,docs):
 a,b=map(F,ends.split()); assert a*b>0
 x,r,c,u,pan,skip=get(q,orig,tail);count+=len(pan)
 y,t,g,v,_,_=get(q,fresh,live)
 new=sum(cost for j,cost in newedges[q].values())
 print('\nQ',q,'panels',len(pan),'skipped',skip,'mid',ff(x),'radius',ff(r),'edge',ff(c),'ang',ff(u))
 for name,mid,rad in [('stored',x,r+c+u),('fresh',y,t+g+v),('new tails',y,t+new+other[q])]:
  print(name,ff(mid-rad),ff(mid+rad))
  assert a<=mid-rad<=mid+rad<=b,(q,name)
 for n in (32,64,112):
  m=[vals[q,n,*k] for k in pan]
  s=sum(row[0] for row in m);di=sum(row[1] for row in m)
  errs=[abs(v[0]-pt)-rr for v,(pt,rr) in zip(m,pan.values())]
  if n==112:
   for k,err in zip(pan,errs):
    if err>0:print("recheck",q,*k,"miss",ff(err),"stored",*(ff(xx) for xx in pan[k]))
  print(n,'sum',ff(s),'direct',ff(di),'diff-mid',ff(s-x),'direct-mid',ff(di-x),'largest panel miss',ff(max([0]+errs)),'miss count',sum(u>0 for u in errs),'max density/current errors',ff(max(row[2] for row in m)),ff(max(row[3] for row in m)))
  assert a<=s<=b and a<=di<=b
assert count==882
for lo,hi in zip(list(cases)[3::2],list(cases)[4::2]):
 assert F(hi)-F(lo)==F(9,10**11)
print('all nine rows enclosed; all 882 integrated panels, three exact widths')
for f,s in re.findall(r'^@ (.*)\n([^@]+)',Path('checks/matchedges.raw').read_text(),re.M):
 assert orig[f]==s
 print('seriesA supplemental',f,'identical')
ok=0;bad=0;big=F(0);count=0
for row in Path('checks/octave.raw').read_text().splitlines():
 q,l,t,i,n,*vs=row.split()
 key=q,int(n),int(l),int(t),int(i)
 assert key not in vals
 vals[key]=tuple(map(F,vs))
for q in cases:
 x,r,c,u,pan,skip=get(q,orig,tail)
 total=F(0);direct=F(0)
 for k,(pt,rr) in pan.items():
  n=264 if k[2]==11 else 112
  row=vals[q,n,*k]
  if k[2]==11:
   count+=1
   a=vals[q,180,*k]
   if abs(a[0]-pt)>rr: print('180 miss',q,k,ff(a[0]-pt),ff(rr))
  total+=row[0];direct+=row[1]
  if abs(row[0]-pt)>rr:
   print('binary128 miss',q,k,ff(row[0]-pt),ff(rr))
   bad+=1
  else:ok+=1
  big=max(big,row[2])
 print('refined total',q,ff(total),'direct delta',ff(direct-total))
print('Octave 11',count,'binary128 hits',ok,'miss',bad,'max pointwise discrepancy',ff(big))
mp={}
for row in Path('checks/mp.raw').read_text().splitlines():
 q,l,t,i,n,*vs=row.split()
 mp[q,int(l),int(t),int(i)]=tuple(map(F,vs))
assert len(mp)==90
hits=0
for q in cases:
 _,_,_,_,pan,_=get(q,orig,tail)
 for k,(pt,rr) in pan.items():
  v=mp[q,*k] if k[2]==11 else vals[q,112,*k]
  if abs(v[0]-pt)>rr:print('MP miss',q,k,ff(v[0]-pt),ff(rr))
  else:hits+=1
print('MPFR replacement for all j=11, agreement',hits,'of 882')
assert hits==882
# exact containment of the printed archive flux strings, as well as a fresh reduction
totals=[r for r in Path('logs/verified.log').read_text().splitlines() if r.startswith('TOTAL ')]
for s,ends in zip(totals,docs):
 a,b=map(F,ends.split());v,r=pairs(s)[-1]
 assert a<=v-r<=v+r<=b
print('all nine printed outer roundings OK')
assert len(totals)==9
allorig={}
for f,s in orig.items():
 if f.startswith('edge'):continue
 for row in s.splitlines():
  q,l,t,_,_,i,*_=row.split()
  allorig[q,int(l),int(t),int(i)]=pairs(row)[0]
seen=set();tighter=0;ss={}
for row in Path('checks/strong.raw').read_text().splitlines():
 q,l,t,prec,base,i,n,*_=row.split()
 k=(q,int(l),int(t),int(i))
 assert prec=='512' and k in allorig and k not in seen
 seen.add(k);x,r=allorig[k];(y,d),=pairs(row)
 assert abs(x-y)<=r+d,(k,x,r,y,d)
 tighter+=int(d<r)
 if int(i)>=begin(q,int(l)):ss.setdefault(q,[]).append((y,d))
assert seen==allorig.keys()
print('higher order 512-bit raw overlap',len(seen),'narrower',tighter)
for q,ends in zip(cases,docs):
 lo,hi=map(F,ends.split())
 v=sum(a for a,r in ss[q]);dr=sum(r for a,r in ss[q])
 extra=other[q]+sum(cost for j,cost in newedges[q].values())
 print('higher order + independent budget',q,len(ss[q]),ff(v),ff(dr),ff(extra),ff(v-dr-extra),ff(v+dr+extra))
 assert lo<=v-dr-extra<=v+dr+extra<=hi
from collections import Counter
bits=Counter()
for f,content in orig.items():
 if not f.startswith('0'):continue
 for row in content.splitlines():
  q,l,t,p,_,i,*_=row.split()
  if int(i)>=begin(q,int(l)):bits[int(p)]+=1
print('retained precision counts',bits)
print('direct comparisons using final independent quadrature')
for q in cases:
 _,_,_,_,pan,_=get(q,orig,tail)
 m=[mp[q,*k] if k[2]==11 else vals[q,112,*k] for k in pan]
 print(q,'independent reduced',ff(sum(v[0] for v in m)),'unreduced',ff(sum(v[1] for v in m)),
       'absolute aggregate discrepancy',ff(abs(sum(v[0]-v[1] for v in m))),
       'max node current',ff(max(v[3] for v in m)),'max density',ff(max(v[2] for v in m)))
if Path('checks/enclosures.md').is_file():
 reportrows=[s for s in Path('checks/enclosures.md').read_text().splitlines() if s.startswith('| 0.')]
 assert len(reportrows)==9
 for row in reportrows:
  q,n,total,scale,*intervals=[v.strip() for v in row.split('|')[1:-1]]
  e=int(scale[2:].translate(str.maketrans('⁻⁰¹²³⁴⁵⁶⁷⁸⁹','-0123456789')))
  ranges=[[F(w.strip().replace('−','-'))*F(10)**e for w in i[1:-1].split(',')] for i in intervals]
  x,r,c,u,pan,_=get(q,orig,tail)
  assert len(pan)==int(total) and cases[q][0]==int(n)
  assert ranges[0][0]<=x-r-c-u<=x+r+c+u<=ranges[0][1]
  y=sum(a for a,d in ss[q]);v=sum(d for a,d in ss[q])+other[q]+sum(cost for j,cost in newedges[q].values())
  assert ranges[1][0]<=y-v<=y+v<=ranges[1][1]
 print('18/18 outward bounds in endpoint table verified')
