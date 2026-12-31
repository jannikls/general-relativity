if not __debug__:raise SystemExit('assertions needed')
import re,sys,hashlib
from pathlib import Path
a,b=sys.argv[1:3]
names={'vertical':['vertical'],'group':['g0-A','follow-A'],'extra':['rim-A','extra-B','refine-B'],'core':['part1-A','part2-A','part3-A'],'fix':['fix-A'],'direct':['low-A','high-A','next-A','extend-A','short-B']}
tasks=[];results=[]
for name in names[a]:
 if name!='vertical' and (b=='512')!=name.endswith('-B'):continue
 rows=Path('data/'+name+'.txt').read_text().splitlines()
 archived={}
 for x in Path('logs/'+name+'.log').read_text().splitlines():
  if not x.startswith('ROW '+b+' '):continue
  head,body=x.split(' : ',1)
  i=int(head.split()[2])
  assert 0<=i<len(rows) and i not in archived and rows[i].split()==head.split()[3:]
  archived[i]=body
 assert sorted(archived)==list(range(len(rows)))
 ix=range(len(rows))
 if len(sys.argv)==3:print('ASSIGNED',name,len(ix),len(rows))
 for i in ix:
  tasks.append(rows[i]);results.append(archived[i])
if len(sys.argv)==3:
 Path('data/ref.txt').write_text(''.join(x+'\n' for x in tasks))
else:
 lines=Path('report').read_text().splitlines()
 assert lines[0].startswith(f'BEGIN ref {b} {len(tasks)} ')
 from fractions import Fraction as Q
 def endpts(txt):
  for tok in re.findall(r'\[[^]]+\]|\S+',txt):
   val,_,rad=tok.strip('[]').partition(' +/- ')
   m=Q(val);r=Q(rad or '0')
   yield m-r,m+r
 seen=set();changed=0;total=Q(0);peak=Q(0)
 for line in lines[1:]:
  k,s=line.split(' : ',1);_,p,i,*args=k.split();i=int(i)
  assert 0<=i<len(tasks) and i not in seen and p==b and tasks[i].split()==args
  seen.add(i)
  assert 'ERROR' not in s
  if s.split()!=results[i].split():
   changed+=1
   if a in ('direct','core','fix'):
    old=list(map(int,results[i].split(' : ')[-1].split()))
    new=list(map(int,s.split(' : ')[-1].split()))
    assert len(old)==len(new) and min(new)>=0
    delta=Q(max(abs(r-R) for r,R in zip(new,old)),10**12)
    total+=delta;peak=max(peak,delta)
    continue
   old=list(endpts(results[i])); new=list(endpts(s)); assert len(new)==len(old)
   if a!='vertical':
    assert old[-1]==new[-1]
    old=old[:1];new=new[:1]
   for (l,r),(L,R) in zip(old,new):
    delta=abs(R-r)
    total+=delta;peak=max(peak,delta)
    assert delta<Q(1,10**9),(line,results[i])
 assert total<Q(1,10**13)
 assert sorted(seen)==list(range(len(tasks)))
 print(a,lines[0],hashlib.sha256(Path('report').read_bytes()).hexdigest(),'different renderings',changed,'sum abs charge deltas',float(total),'peak',float(peak))
