"""Exact postprocessor. Run from archive root with Python 3 on a worker."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as Dec,getcontext
from collections import Counter
import re,sys,hashlib
getcontext().prec=60
M=10**6
EX=(Q(8805170,10**12),Q(15280303,10**12))
def require(x,*msg):
 if not x: raise ValueError(msg)
renamed={}
for row in Path('data/renaming.txt').read_text().splitlines():
 old,new,file=row.split()
 require(file not in renamed,'duplicate name',file)
 renamed[file]=(old,new)
def published_hash(file):
 key=hashlib.sha256(Path(file).read_bytes()).hexdigest()
 if str(file) in renamed:
  old,new=renamed[str(file)]
  require(key==new,'published hash',file)
  return old
 return key
def fmt(x):return str(Dec(x.numerator)/Dec(x.denominator))
def outward(a,b):
 scale=10**50
 return fmt(Q(floor(a*scale),scale)),fmt(Q(ceil(b*scale),scale))
def ball(t):
 if t.startswith('['):
  a,b=t[1:-1].split(' +/- ')
  m,d=Q(a),Q(b);require(d>=0,t)
  return m-d,m+d
 v=Q(t);return v,v
def fields(s):
 t=re.findall(r'\[[^\]]+\]|\S+',s)
 return [ball(a) for a in t]
def floor(v):return v.numerator//v.denominator
def ceil(v):return -floor(-v)
def readrows(src):
 D={}
 for r,name in enumerate(('direct','translated')):
  z=src.split('def '+name+' : List Cell := [')[1].split(']')[0]
  for l,u,g,p,h in re.findall(r'\((\d+), (\d+), (-?\d+), (-?\d+), (-?\d+)\)',z):
   k=r,int(l),int(u)
   require(k not in D,k); D[k]=(int(g),int(p),int(h))
  prev=0
  for c,l,u in D:
   if c==r: require(l==prev and l<u,k);prev=u
  require(prev==(530 if r else 3600),prev)
 require(Counter(k[0] for k in D)=={0:52,1:32},'chain count')
 return D
src=Path('lean/SMProfile.lean').read_text()
ROWS=readrows(src)
def checktable():
 require([tuple(map(int,l.split())) for l in Path('data/rows.txt').read_text().splitlines()]==
         [k+(g,p,w,g+p+w,g+p+3*w) for k,(g,p,w) in ROWS.items()],'published rows differ from Lean')
def parse(text,subset=False):
 out={}
 for line in text.splitlines():
  if not line.startswith('row '):continue
  _,r,l,u,v=line.split(maxsplit=4)
  k=int(r),int(l),int(u)
  require(k not in out and k in ROWS,k)
  b=fields(v)
  require(len(b)==5 and all(x>=0 for x,y in b[:4]),line)
  raw=b[0][0]-sum(y for x,y in b[1:4])
  require(raw<=b[4][1]+Q(1,10**7) and b[4][0]<=b[0][1]-sum(x for x,y in b[1:4]),'inconsistent decomposition',line)
  safe=min(b[4][0],raw)-EX[k[0]]
  n=floor(b[0][0]*M)-sum(ceil(y*M) for x,y in b[1:4])-ceil(EX[k[0]]*M)
  require(n<=safe*M,'component rounding')
  out[k]=n,safe,b
 if not subset:require(set(out)==set(ROWS),'missing rows')
 return out
def checkcover(root,bits):
 allrows=[]
 for i,j in enumerate((4,2,1)):
  def file(stage):
   s=(root/f'{bits}.{j}.{stage}').read_text()
   version='3.6.0' if root.name=='arm' else '3.0.1'
   n=1 if stage in ('exterior','site') else 4 if root.name=='arm' else 8 if root.name=='linuxB' else 14 if stage=='nodes' else 10
   require(s.startswith(f'FLINT {version} bits {bits} workers {n}\n') and 'FAILED' not in s,stage)
   return s
  nodes=file('nodes')
  require('complete 210/210' in nodes and 'count 604800 worst w radius ' in nodes and '\nreal' in nodes,'nodes')
  require('closed boxes 11980800 max charge' in file('grid'),'grid')
  require('1300 angular slabs, ranks and complement' in file('angular'),'angular')
  witness=file('site').splitlines()
  require(witness[1].startswith(f'j {j} ') and witness[-1]=='disjoint PASS','witness',j)
  u,v=map(ball,witness[2].split('correct upper ')[1].split(' legacy lower '))
  require(u[1]<Q([129,109,94][i],10**6) and Q([9070,7206,4533][i],10**4)<v[0],'disjoint mass')
  require('11616 contour boxes done' in file('far'),'far')
  E=file('ellipse').splitlines(); require(len(E)==4 and fields(E[-1].split('error ')[1])[0][1]*(4 if j==1 else 1)<Q(1,10**7),'ellipse')
  C=file('cone').splitlines()
  require(re.fullmatch(r'skipped \d+ misses 0',C[-1]),'misses')
  for l,a in zip(C[-3:-1],[5,7]):require(fields(l.split('upper ')[1])[0][1]<-Q(a,10),'cone')
  X=file('exterior').splitlines();require(X[-1]=='exterior PASS','exterior')
  d={l.split()[0]:fields(l.split(' ',1)[1])[0][1] for l in X[1:-1]}
  require(d['first_charge']<EX[0] and d['second_charge']+d['translated_t_above_4_within']<EX[1],'budget')
  c=file('cover')
  require(f'SPINx2 {j} ranks 5 {1 if j==1 else 2}' in c and c.splitlines()[-1]=='rows done 84' and len(c.splitlines())==90,'completion')
  z=parse(c)
  miss=[(k,v[0],ROWS[k][i],floor(v[1]*M)) for k,v in z.items() if v[1]*M<ROWS[k][i] or v[0]<ROWS[k][i]]
  if miss:print('INSUFFICIENT',j,miss)
  require(not miss,root,bits,j)
  print(root.name,bits,j,'84 rows; component differences',sum(v[0]!=ROWS[k][i] for k,v in z.items()),'shortfalls',len(miss))
  allrows.append(z)
 return allrows
def envelope(v):
 return min(a for a,b in v),max(b for a,b in v)
def overlap(u,v):
 return max(u[0],v[0])<=min(u[1],v[1])
def plus(u,v):
 return u[0]+v[0],u[1]+v[1]
def times(u,c):
 return min(c*u[0],c*u[1]),max(c*u[0],c*u[1])
def limits():
 lohi=re.findall(r'^  s[0h12] : (-?\d+\.\d+) ≤ c[0h12] ∧ c[0h12] ≤ (-?\d+\.\d+)$',src,re.M)
 require(len(lohi)==4,'Limits')
 return {j:(Q(x),Q(y)) for j,(x,y) in zip((0,1,2,4),lohi)}
def aggregate(root,bits):
 def read(tag):
  s=(root/f'{bits}.{tag}').read_text()
  version='3.6.0' if root.name=='arm' else '3.0.1'
  n=1 if tag in ('extra','join') else {'arm':4,'linuxA':10,'linuxB':8}[root.name]
  suffix='panels 640' if tag=='complex' else 'workers '+str(n)
  tagword=f'FLINT {version} bits {bits} {suffix}'
  require(s.count(tagword)==(3 if tag=='join' else 1) and 'FAILED' not in s,tag)
  return s
 co=read('complex')
 require(len(re.findall(r'ellipse [0-3] strips 2048 verified',co))==4,'strips')
 for i,y in enumerate([32,139,63,207]):
  require(ball(co.split(f'complex box {i} log upper ')[1].splitlines()[0])[1]<y,'log',i)
 ext=Q(3,10**30)
 require(0<ball(co.split(' total ')[1].strip())[1]<ext,'budget')
 path=read('path')
 for i in range(3):require(ball(path.split(f'face {i} maximum excess ')[1].splitlines()[0])[1]<0,'path')
 join=read('join')
 errs=re.findall('matching error (.*)',join)
 require(len(errs)==3 and all(ball(t)[1]<Q('3.641e-11') for t in errs),'matching')
 x=read('extra');require('extra PASS' in x,'extra')
 b,f=map(ball,x.split('Bose ')[1].splitlines()[0].split(' Weyl '))
 require(overlap(times(b,Q(3,4)),f),'thermal')
 s=read('sum')
 require(s.count('FLINT ')==1 and 'P 248 GL 254 172 316' in s,'sum header')
 for r in (0,1):
  line=s.split(f'tower {r} EM and Hurwitz agree 248 mass ')[1].splitlines()[0]
  mass,tail=map(ball,line.split(' above4095 '))
  require(Q('4e-8')<mass[0]<mass[1]<Q('4.2e-8') and Q('2.42e-12')<tail[0]<tail[1]<Q('2.43e-12'),'tower weight')
 levels={};samples={};totals={}
 for l in s.splitlines():
  if l.startswith('level '):
   _,j,k,m,v=l.split(maxsplit=4);key=int(j),int(k)
   require(key not in levels,'repeat level',key);levels[key]=(int(m),ball(v))
  elif l.startswith('sample '):
   _,j,i,v=l.split(maxsplit=3);key=int(j),int(i)
   require(key not in samples,'repeat sample',key);samples[key]=ball(v)
  elif l.startswith('aggregate '):
   j=int(l.split()[1]);require(j not in totals,'duplicate aggregate')
   low,high,raw,expanded=map(ball,re.split(r' high | sum | expanded ',l.split(' low ')[1]))
   require(overlap(plus(low,high),raw) and overlap(raw,expanded),'decomposition')
   require(expanded[1]-expanded[0]<Q('2e-29'),'resolution',j)
   totals[j]=(low,high,raw,expanded)
 J=(0,1,2,4)
 require(set(totals)==set(J) and set(samples)=={(j,i) for j in J for i in range(248)},'samples')
 require(set(levels)=={(j,k) for j in J for k in range(1-j,160,2)},'levels')
 out={}
 for j in J:
  q=(0,0)
  for k in range(1-j,160,2):
   m,v=levels[j,k];require(m==(2 if j and k>=j+1 else 1),'multiplicity')
   q=plus(q,times(v,m))
   if j in (1,2) and abs(k)<j:require(overlap(v,f if j==1 else b),'exception')
  l,h,z,e=totals[j];require(overlap(q,l),'partial sum')
  # Enclose the correction of the printed raw sum, as well as the independently printed expanded ball.
  out[j]=envelope([plus(z,(-ext,ext)),e])
  a,c=limits()[j];require(a<=out[j][0]<=out[j][1]<=c,'Lean interface',j,out[j])
 print(root.name,bits,'Landau levels',len(levels),'samples',len(samples),'samples tallied, limits checked')
 return out,samples|{(j,-1000+k):v for (j,k),(m,v) in levels.items()}
def checklean():
 code=src+'\n'+Path('lean/Derivation.lean').read_text()
 require(not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',code),'Lean bypass')
 names=re.findall(r'^theorem (\w+)',code,re.M)
 log=Path('logs/lean.log').read_text()
 require(log.startswith('Lean (version 4.37.1,'),'lean version')
 for f in Path('lean').iterdir():
  if f.suffix in ('.lean','.sh'):
   require(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name in Path('data/lean.sha256').read_text(),'Lean source hash',f)
 pos,neg=log.split('positive modules checked\n')
 require('error:' not in pos and 'warning:' not in pos and 'sorry' not in pos,'Lean positive')
 seen=re.findall(r"^'SMProfile\.(\w+)' (?:does not depend on any axioms|depends on axioms: \[[^\]\n]+\])$",pos,re.M)
 require(sorted(names)==sorted(seen) and len(set(names))==len(names)==100,'axiom inventory')
 for r in re.findall(r'depends on axioms: \[(.*)\]',pos):require(set(r.split(', '))<={'propext','Classical.choice','Quot.sound'},r)
 code=Path('lean/Mutations.lean').read_text()
 starts=[n for n,l in enumerate(code.splitlines(),1) if l.startswith('example ')]
 err=re.findall(r'^Mutations.lean:(\d+):\d+: error: (.*)$',neg,re.M)
 require(len(starts)==len(err)==34 and neg.endswith('mutation exit 1\n'),'mutation total')
 for (n,m),start,end in zip(err,starts,starts[1:]+[len(code.splitlines())+1]):
  require(start<=int(n)<end and m.startswith(('Type mismatch','Tactic `decide` proved','unsolved goals')),'bad rejection',n,m)
 print('Lean 4.37.1 checked',len(names),'theorems,',len(err),'distinct negative examples rejected')
def comparisons():
 metrics={}
 for k,(g,p,w) in ROWS.items():
  r,l,h=k
  weight=M if r else M+l*l+l*l//2
  for tag,n,target in [('g',None,16712),('one',1,10930),('three',3,5838),('five',5,746)]:
   v=g if n is None else min(g+p,g+p+n*w)
   require(v*weight>=target*M,k,tag)
   metrics[tag]=min(metrics.get(tag,(10**18,None)),(v*weight,k))
 for k,(v,r) in metrics.items():print(k,'weighted minimum',fmt(Q(v,M*M)),r)
 for end in (530,100,10):
  print('translated through',end,'N=1,3',*(min(g+p+n*w for (r,l,h),(g,p,w) in ROWS.items() if r and h<=end) for n in (1,3)))
 require(3600*530**2>1000**3,'seam')
def check_reference():
 log=Path('logs/arm/unshared.log').read_text()
 require(log.count('rows done 1\n')==24 and '\nexit 0\n' in log,'unshared')
 for f in Path('checks/unshared').iterdir():
  key=published_hash(f)
  require(key+'  '+str(f) in log and key+'  src/'+f.name in Path('data/smxi-inputs.sha256').read_text(),'unshared source')
 for i,j in enumerate((4,2,1)):
  z=parse(Path(f'logs/arm/256.{j}.cover').read_text())
  u=parse('\n'.join(x.split('rows done')[0] for x in log.split('SPINx2 ')[1:] if x.startswith(f'{j} ')),True)
  require(set((k[0],k[1]) for k in u)=={(0,l) for l in (0,100,200,1600,3500)}|{(1,l) for l in (0,100,520)},'unshared cells')
  mx=max(abs(v[1]-z[k][1]) for k,v in u.items())
  require(mx<Q('1e-6') and all(v[1]*M>=ROWS[k][i] for k,v in u.items()),'unshared floors',j)
  print('unshared reference j',j,'8 checks maximum absolute net difference',fmt(mx))
def ledger(covers):
 # Emit exact lower bounds in integral trillionths. Every entry is rounded down.
 lines=['chart\tleft_milli\tright_milli\tj\tLean_micro\tcomponent_min_micro\tarm256_pico\tarm512_pico\tlinuxA_256_pico\tlinuxA_512_pico\tlinuxB_256_pico\tlinuxB_512_pico']
 for k,row in ROWS.items():
  for i,j in enumerate((4,2,1)):
   h=[floor(z[i][k][1]*M*M) for z in covers]
   require(min(h)>=M*row[i],'ledger floor')
   fields=(*k,j,row[i],min(z[i][k][0] for z in covers),*h)
   lines.append('\t'.join(map(str,fields)))
 val='\n'.join(lines)+'\n'
 if '--ledger' in sys.argv:Path('data/ledger.tsv').write_text(val)
 else:require(Path('data/ledger.tsv').read_text()==val,'ledger mismatch')
# These two diagnostic scripts changed after the recorded runs. Bind both
# versions explicitly and keep the original worker fingerprints intact.
diagnostic_revisions = {
 'checks/scaling.py': (
  'c7e01fc2ee8f273c34ed24a219db6292e381ec4ead1f77574309274a17640201',
  'e87814b8819bb892bd3a99851f1bc97aa8b46a48cfbe3029e8e1e8b886549296'),
 'checks/identities.py': (
  'd35725d1e6d22f5814c34291ccfd2e359e63e37134cda673ffe82fd7c76078fa',
  'b1cc74bfbc8b168fba380548a68e9f61d65effbb534a7973a30a8a78c6c1ae36'),
}
def audit():
 checktable();checklean();comparisons()
 boxes=[];allsets=[];covers=[]
 for host in ('arm','linuxA','linuxB'):
  root=Path('logs')/host
  machine={'arm':'arm','linuxA':'linuxA','linuxB':'linuxB'}[host]
  recorded={}
  for l in Path(f'data/{host}.sha256').read_text().splitlines():
   digest,fn=l.split('  ')
   expected=digest
   if host=='linuxB' and fn in diagnostic_revisions:
    original,expected=diagnostic_revisions[fn]
    require(digest==original,'original worker source',fn)
   require(fn not in recorded and published_hash(fn)==expected,'worker source',fn)
   recorded[fn]=digest
  for file in ('src/nodes.cpp','src/cover.cpp','src/integrate.hpp','checks/site.cpp','checks/join.cpp','checks/extra.cpp','landau/sum.cpp','landau/path.cpp','landau/complex.cpp'):
   require(file in recorded,'missing source',file)
  if host=='linuxB':require(diagnostic_revisions.keys()<=recorded.keys(),'missing diagnostic digest')
  timings=list(root.glob('*.time'))
  require(len(timings)==48 and all(f.stat().st_size>0 for f in timings),'timings',host)
  if host!='arm':
   require(all('Exit status: 0' in f.read_text() for f in timings),'timed stage failed',host)
   peak=max(int(re.search(r'Maximum resident set size \(kbytes\): (\d+)',f.read_text()).group(1)) for f in timings)
   print(host,'largest timed stage resident KiB',peak)
   if host=='linuxA':require(peak<780000,'memory limit')
  for stage in ('start','cover','landau','extra'):
   log=(root/(stage+'.log')).read_text()
   require(log.splitlines()[1]==machine,'host',host,stage)
   require('\nexit 0\n' in log,'stage failed',host,stage)
   if stage in ('cover','landau'):
    folder='src' if stage=='cover' else 'landau'
    for f in Path(folder).iterdir():
     if f.suffix not in ('.hpp','.cpp','.inc'):continue
     require(published_hash(f)+'  '+str(f) in log,'source mismatch',f)
  for bits in (256,512):
   covers.append(checkcover(root,bits))
   out,s=aggregate(root,bits); boxes.append(out);allsets.append(s)
 for k in allsets[0]:
  require(max(s[k][0] for s in allsets)<=min(s[k][1] for s in allsets),'Landau sample disagreement',k)
 check_reference()
 for i in range(3):
  span=max(max(v[i][k][1] for v in covers)-min(v[i][k][1] for v in covers) for k in ROWS)
  print('max absolute row spread j', (4,2,1)[i],fmt(span))
  require(span<Q('2.84e-11'),'spread')
  for k in ROWS:
   vals=[v[i][k][0] for v in covers]
   if min(vals)!=ROWS[k][i]:print('extra micro-units',k,(4,2,1)[i],min(vals)-ROWS[k][i])
 original=parse(Path('data/earlier-rows.txt').read_text())
 for r in [0,1]:
  ratios=[v[2][4][0]/max(z[0][k][2][4][1] for z in covers) for k,v in original.items() if k[0]==r]
  ratios=[x for x in ratios if x>1]
  require(len(ratios)==[3,22][r],'legacy comparison',r)
  print('earlier draft raw over corrected raw, chart',r,'count',len(ratios),'min',fmt(min(ratios)),'max',fmt(max(ratios)))
 C={}
 for j in (0,1,2,4):
  C[j]=envelope([u[j] for u in boxes]);print('hull j',j,*map(fmt,C[j]))
  require(max(u[j][0] for u in boxes)<=min(u[j][1] for u in boxes),'limit disagreement')
  require(C[j][1]-C[j][0]<Q('2e-29'),'25 digits')
 b=plus(C[4],C[2]);w=C[1]
 crit=b[0]/-w[0],b[1]/-w[1]
 print('critical ratio',*outward(*crit))
 require(Q('575.672')<crit[0]<crit[1]<Q('575.678'),'critical ratio')
 require(Q('575.6747143809607358519619')<crit[0]<crit[1]<Q('575.6747143809607358519620'),'sharp enclosure')
 for n in (1,3,575,576):
  z=plus(b,times(w,n));print('N',n,*map(fmt,z))
  require((z[1]<0 if n==576 else 0<z[0]),n)
 for n in (1,3):
  z=times(plus(C[2],times(C[1],n)),-1)
  print('matter reduction',n,*outward(z[0]/C[4][1],z[1]/C[4][0]))
 print('unbroken SM',*map(fmt,plus(plus(C[4],times(C[2],12)),plus(times(C[1],45),times(C[0],4)))))
 ledger(covers)
 print('PASS 6 complete runs, 1512 certified spin rows, 0 uncovered intervals')
if __name__=='__main__':audit()
