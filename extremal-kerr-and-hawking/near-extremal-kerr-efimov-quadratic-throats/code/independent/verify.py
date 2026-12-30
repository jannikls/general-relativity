#!/usr/bin/env python3
"""Offline verification. Requires Python 3.10+ and SymPy."""
import sys
sys.dont_write_bytecode=True
import csv,hashlib,json,re,subprocess
from decimal import Decimal as D,getcontext
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parent
import records as remote
src=remote.src
ev=ROOT/'evidence'
getcontext().prec=160
def require(cond,why):
 if not cond:raise ValueError(why)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def records(fname):return (ev/fname).read_text()
def run(path,expected):
 result=subprocess.run([sys.executable,'-B',str(path)],stdout=subprocess.PIPE,text=True,check=True)
 require(result.stdout==records(expected),expected)
class Ball:
 def __init__(self,x):
  a,r=x[1:-1].split('+/-') if x.startswith('[') else (x,'0')
  self.m=D(a.strip() or '0');self.r=D(r)
  require(self.r.is_finite() and self.m.is_finite() and self.r>=0,x)
  self.u=self.m+self.r;self.l=self.m-self.r
  self.sign=int(self.l>0)-int(self.u<0)
  self.norm=abs(self.m)+self.r
 def within(self,x,r):return abs(self.m-D(x))+self.r<=D(r)
 def hits(self,b):return self.l<=b.u and b.l<=self.u
def balls(row):return [Ball(x) for x in row]
def rows(lines,k):
 return [re.findall(r'\[[^\]]+\]|\S+',l)[1:] for l in lines if l.startswith(k+' ')]
def one(lines,k):
 z,=rows(lines,k)
 return z
def table(file):
 with (src/f'results/{file}.tsv').open() as f:return list(csv.reader(f,delimiter='\t'))[1:]
def journal(group,host):
 data=records(group+'-'+host+'.log')
 require(data.endswith('\nCLEAN\n') and data.count('\nCLEAN\n')==1 and not re.search(r'FAIL|error:|\b(?:nan|inf)\b',data,re.I),'run failed')
 log=data.splitlines()
 require(log[0]==host and log[2]=='private scratch','host')
 jobs=list(remote.suites) if group=='replay' else [group]
 require(rows(log,'START')==[[j,remote.digest(j)] for j in jobs],'input digest')
 require([l for l in log if re.fullmatch(r'END [a-z]+',l)]==['END '+j for j in jobs],'completion')
 for job in jobs:
  section=log[log.index('START '+job+' '+remote.digest(job))+1:log.index('END '+job)]
  labels=[l.split()[1:] for l in section if l.startswith('RUN ')]
  require(labels==[[str(b)]+arg.split() for b in (256,512) for arg in remote.suites.get(job,[''])],job+' commands')
  require(section.count('DONE')==len(labels),job+' completion')
  if group=='replay':
   original=src/'evidence'/(('' if job=='src' else job+'-')+host+'.log')
   baseline=original.read_text().split('BUILD release -O3 -ftrapv\n')[1].split('BUILD checked')[0].splitlines()
   def keep(ls):return [l for l in ls if l and not l.startswith(('RUN ','time ','newton ','test '))]
   require(keep(baseline)==keep(section),'fresh release differs '+host+' '+job)
   yield job,keep(section)
  else:
   a=section.index('RUN 512 ' ) if 'RUN 512 ' in section else section.index('RUN 512')
   for bits,lines in [(256,section[1:a]),(512,section[a+1:])]:
    require(lines[-1]=='DONE' and lines[0]=='FLINT '+('3.6.0' if host=='studio' else '3.0.1'),'FLINT')
    yield bits,lines
common={}
def compare(key,x):
 l,u=common.get(key,(x.l,x.u))
 require(max(l,x.l)<=min(u,x.u),'empty intersection '+str(key))
 common[key]=max(l,x.l),min(u,x.u)
def match(key,trial,ref):
 require(len(trial)==len(ref),'columns '+str(key))
 for j,(x,y) in enumerate(zip(balls(trial),balls(ref))):
  require(x.hits(y),f'{key} column {j}')
  compare((key,j),x)
def phase_tables(phases):
 # Consistency calculation on printed midpoints. The enclosures are in the Arb logs.
 from functools import lru_cache
 @lru_cache(None)
 def atan(x):
  for i in range(3):x=x/(1+(1+x*x).sqrt())
  q=-x*x
  partial=D(0)
  for j in reversed(range(80)):partial=partial*q+1/D(2*j+1)
  return 8*x*partial
 pi=16*atan(1/D(5))-4*atan(1/D(239))
 cutoff=2*pi/((D('1476.625')/D('1.616255e-35'))**2-2*pi)
 counts=table('counts')
 pairs=table('pairs')
 require(len(counts)==13 and len(pairs)==39,'counts/pairs grid')
 for row,(m,n,last,nxt) in zip(phases,counts):
  s,d,t=[Ball(x).m for x in row[1:4]]
  def predicted(j):return ((-pi*j-d-t)/s).exp()/2
  a,b=balls([last,nxt])
  require(row[0]==m and a.l>1>b.u and a.l<=predicted(int(n)-1)/cutoff<=a.u and b.l<=predicted(int(n))/cutoff<=b.u,'cutoff count')
  phase=D(0)
  for k in range(1,4):
   phase+=atan(2*s/(2*k-1))
   ratio=(-phase/s).exp()
   temp=ratio*(1+predicted(1))/(1+ratio*predicted(1))
   mm,idx,e,T=pairs.pop(0)
   u,v=balls([e,T])
   require((mm,idx)==(m,str(k)) and u.l<=ratio<=u.u<v.l<=temp<=v.u,'pair ratio')
 return cutoff
def radial(lines,release):
 phases=rows(lines,'PH')
 require(len(phases)==13,'phase count')
 cut=phase_tables(phases)
 for p,t in zip(phases,table('phases')):
  require(p[0]==t[0] and max(x.r for x in balls(p[1:4]))<D('1e-48') and Ball(p[4]).u<0,'phase')
  match(('phase',p[0]),p[1:],t[1:])
 s,m,k=one(lines,'MIN')
 require(k=='47' and Ball(s).within('0.7209124871161741611795075899040101030930451390639584436','1.82e-56'),'global minimum')
 match('minimum',[s,m],rows(release['src'],'MODEL')[0][:2])
 cells,lo=one(lines,'BAND')
 require(cells=='2595' and Ball(lo).l>D('0.02'),'B')
 grid=rows(lines,'MASS')
 require(len(grid)==27 and Counter(r[0] for r in grid)=={'2':1,'3':3,'4':5,'6':7,'8':11},'mass grid')
 for row,t in zip(grid,table('anchors')):
  require(row[:3]==t[:3] and [Ball(x).sign for x in row[3:]]==[Ball(x).sign for x in t[3:5]] and Ball(row[3]).sign*Ball(row[4]).sign==-1,'mass signs')
  for j,x in enumerate(balls(row[3:])):compare(('mass',row[1],j),x)
 pairs=rows(lines,'PAIR')
 reference={(r[0],int(r[1])):r for r in table('roots')}
 require([(r[0],int(r[1])) for r in pairs]==[(m,i) for m in '1.4 1.4366 0.5 1.0 2.0 2.3'.split() for i in range(10,25 if m=='2.3' else 21)],'direct grid')
 passed=deep=0
 for m,n,e,o,h,l,r in pairs:
  i=int(n);ref=reference[m,i]
  match(('law',m,n),[e],[ref[2]])
  a,b,left,right=balls([o,h,l,r])
  require(b.l>0 and left.sign*right.sign==-1,'root signs')
  for j,x in enumerate((a,b,left,right)):compare(('direct',m,n,j),x)
  d=Ball(ref[-1]);width=a.norm+b.u
  require(d.l<=a.u+b.u and d.u>=a.l-b.u,'relative errors')
  if i==10 and m in ('1.4','1.4366'):
   wanted={'1.4':'-7.606199198e-30','1.4366':'-7.162664533e-30'}
   require(abs(a.m-D(wanted[m]))+a.r+b.u<D('2e-39') and d.u<D('-1e-30'),'exceptions')
  elif i<=20:
   require(max(d.norm,width)<=D('1e-30'),'direct tolerance')
   passed+=1
  if i>=20:
   require(width<D('9.01e-38') and d.norm<=D('1.01e-37'),'deep bound')
   deep+=int(i==20)
 require((passed,deep)==(64,6),'counts')
 out=rows(lines,'OUT')
 require([x[:2] for x in out]==[['1.4','384'],['1.4366','384']],'exclusion')
 for m,k,l,h in out:require(Ball(l).u<Ball(h).l and Ball(h).u<D('-4e-29'),'whole interval')
 sun=rows(lines,'SUN')
 require(len(sun)==53,'solar grid')
 prev=D(1)
 for j,((idx,e,y),ref) in enumerate(zip(sun,table('solar')),-1):
  x=Ball(e)
  require(int(idx)==j and x.u<prev and x.l>cut and Ball(y).sign==(-1 if j%2 else 1),'solar')
  match(('solar',j),[e],[ref[2]])
  compare(('solar residual',j),Ball(y));prev=x.l
def arc(lines,release):
 for tag,n,lip,rad,tiny,cap in [('VA',88,40,'5e-5','2e-20','.584'),('CH',160,3,'3e-4','1e-34','.442')]:
  data=rows(lines,tag)
  require([int(r[0]) for r in data]==([-1,*range(n)] if tag=='VA' else [*range(n),-1]),'segment grid')
  for idx,*r in data:
   tail,E,B,Y,U,force=balls(r)
   rho=D(tiny if idx=='-1' else rad)
   require(0<=tail.l<=E.u and 0<=E.l and B.l>=1 and Y.l>=0 and force.l>0,'parametrix')
   lo=E.l+B.l*(Y.l/rho+lip*rho);hi=E.u+B.u*(Y.u/rho+lip*rho)
   require(hi<D(cap) and U.u<D(cap) and U.l<=hi and U.u>=lo,'contraction')
 f,=one(lines,'KERR')
 require(Ball(f).within('3.593280737181402939','5.27e-19') and Ball(f).r<D('6e-21'),'vacuum precision')
 match('Kerr',[f],rows(release['branch'],'JOIN')[0])
 end=rows(lines,'VACEND')
 require(len(end)==88,'endpoints')
 last=Ball(f).l
 for i,(r,t) in enumerate(zip(end,table('vacuum'))):
  a,b,c=balls(r[1:])
  require(int(r[0])==i and a.u<last and b.sign==(1 if i<=81 else -1) and c.u<0,'vacuum switch')
  match(('vac',i),r[1:],t[1:]);last=a.l
 require(Ball(one(lines,'NEST')[0]).u+D('1e-34')<D('.0003'),'refined solution')
 axis=one(lines,'POLE')
 match('axis',axis,rows(release['maxwell'],'AXIS')[0])
 spin,mass=one(lines,'TIP')
 match('tip',[spin,mass],rows(release['maxwell'],'LABELS')[0])
 require(Ball(spin).within('0.01951969366738631914475483742','2e-30') and Ball(mass).within('1.03370800916977391019490579','4e-32'),'charged tip')
 q,j=balls(axis[-2:])
 m2=(q.m**2+(q.m**4+4*j.m**2).sqrt())/2
 require(abs(j.m/m2-Ball(spin).m)<D('1e-29') and abs((m2/2).sqrt()-Ball(mass).m)<D('1e-30'),'charges')
def finite(lines,bits,release):
 sch=rows(lines,'SCHUR')
 require([(int(r[0]),int(r[1]),int(r[2])) for r in sch]==[(n,m,i) for n,m in [(30,18),(42,27),(50,34)] for i in ([-1,1] if n==30 else [-1,1,0,-2,2])],'finite grid')
 i=(bits==512)
 ref=rows(release['coarse'],'SAMPLE')[2*i:2*i+2]+rows(release['charged'],'SAMPLE')[10*i:10*i+10]
 require(len(ref)==12,'reference grid')
 for (n,m,j,ratio,q),s in zip(sch,ref):
  z=Ball(q);a=Ball(ratio)
  require(0<=a.l<=a.u<D('.06') and z.sign==(-1 if n=='30' or j=='1' else 0 if j=='0' else 1),'finite sign')
  require(z.r<D('4e-8' if j=='0' else '1e-39'),'finite radii')
  match(('Schur',n,j),[q],[s[-1]])
def drift(lines,release):
 marg=one(lines,'MARG')
 match('marginal',marg,rows(release['src'],'MARGINAL')[0])
 require(Ball(marg[1]).hits(Ball(rows(release['branch'],'JOIN')[0][0])),'Kerr consistency')
 pred=rows(lines,'PRED')
 require(len(pred)==27 and len(rows(lines,'PH'))==33,'anchor predictions')
 for r,t in zip(pred,table('anchors')):
  require(r[:3]==t[:3],'anchor label')
  match(('prediction',r[1]),r[3:],[t[-1]])
  require(Ball(r[-1]).norm<D('.0014' if r[0]=='2' else '.00006'),'anchor error')
 theory={r[0]:r[-1] for r in rows(lines,'PH')}
 expected=[r for r in table('roots') if int(r[1])<10]
 early=rows(lines,'EARLY')
 require(len(early)==len(expected)==12,'early grid')
 for r,t in zip(early,expected):
  require(r[:2]==t[:2] and Ball(r[3]).sign*Ball(r[4]).sign==-1,'early signs')
  match(('early',r[0],r[1]),[r[2]],[t[-1]])
 delta=rows(lines,'DELTA')
 require(len(delta)==6,'drift grid')
 for (m,x),ref in zip(delta,table('drift')):
  require(m==ref[0],'drift label')
  match(('drift',m),[x,theory[m]],ref[2:])
  a,b=balls([x,theory[m]])
  require(abs(a.m-b.m)+a.r+b.r<D('2e-9')*abs(b.m),'drift mismatch')
def controls():
 host='studio'
 ref=dict(journal('replay',host))
 count=0
 for kind,operation,key,where,col,value in [
   ('radial',radial,'PAIR',('1.4','20'),5,'1.2e-37'),
   ('radial',radial,'SUN',('25',),3,'0'),
   ('radial',radial,'MASS',('2',),4,'0'),
   ('radial',radial,'PH',('1.4366',),2,'0.95'),
   ('radial',radial,'OUT',('1.4',),4,'0'),
   ('radial',radial,'MIN',(),1,'0.72'),
   ('driftcheck',drift,'DELTA',('1.4',),2,'-1'),
   ('arc',arc,'VACEND',('82',),3,'1'),
   ('arc',arc,'KERR',(),1,'3.6'),
   ('arc',arc,'CH',('150',),5,'1'),
   ('arc',arc,'NEST',(),1,'0.0004'),
   ('arc',arc,'TIP',(),1,'0.01952'),
   ('finite',lambda x,y:finite(x,256,y),'SCHUR',('50','34','1'),5,'1')]:
  common.clear()
  bits,lines=next(journal(kind,host))
  i=next(i for i,l in enumerate(lines) if l.startswith(key+' ') and tuple(l.split()[1:1+len(where)])==where)
  tokens=re.findall(r'\[[^\]]+\]|\S+',lines[i])
  require(tokens[col]!=value,'unchanged control')
  tokens[col]=value
  lines[i]=' '.join(tokens)
  try:operation(lines,ref)
  except ValueError:count+=1
  else:raise ValueError('surviving mutation '+key)
 print(count,'independent log mutations rejected without hash checks')
def tests():
 for name in ('tensor','identities'):run(ROOT/f'src/{name}.py',name+'.log')
 common.clear()
 for host in remote.hosts:
  release=dict(journal('replay',host))
  for bits,lines in journal('radial',host):radial(lines,release)
  for bits,lines in journal('driftcheck',host):drift(lines,release)
  for bits,lines in journal('arc',host):arc(lines,release)
  for bits,lines in journal('finite',host):finite(lines,bits,release)
  print(host,'256/512 release comparison, phases, roots, signs, arcs and finite Hessians passed')
 require(len(common)==901,'coverage')
 print(len(common),'common interval intersections')
 controls()
if __name__=='__main__':tests()
