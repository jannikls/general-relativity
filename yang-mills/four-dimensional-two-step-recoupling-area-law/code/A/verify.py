"""Read-only local verification of recorded results, inputs and Lean coverage."""
import sys
if not __debug__:raise SystemExit("Run with assertions enabled")
import base64,gzip,json,hashlib,os,re
from pathlib import Path as P
from controls import validate
from extract import output
from quart import quart
from layer.pack import pack,aux
hosts=['nodeA','nodeB','nodeC']
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def match(p,s):
 assert digest(p)+'  '+p.name+'\n' in s,p
def receipt(file):
 s=P('logs',file).read_text()
 assert 'verified cleanup '+s.splitlines()[0].split()[1] in s and '\nelapsed ' in s,file
 return s
def source(p,s):
 match(p,s)
 for name in re.findall(r'#include "([^"]+)"',p.read_text()):source(P('src',name),s)
def inventory(file,count):
 rows=P(file).read_text().splitlines()
 assert all(re.fullmatch(r'[0-9a-f]{64}  .+',r) for r in rows)
 values={r[66:]:r[:64] for r in rows}
 assert len(values)==len(rows)==count,file
 return values
src=inventory('data/upstream.sha256',57)
if '--receipts-only' not in sys.argv:
 seal=inventory('SHA256SUMS',177)
 actual={str(f) for f in P('.').rglob('*') if f.is_file()}-{'SHA256SUMS'}
 assert actual==set(seal),actual^set(seal)
 for p,h in seal.items():assert not P(p).is_symlink() and digest(P(p))==h,p
 print('SHA256SUMS OK')
peak=0
for job in ['inputs','su2','lift','three','refined','pages','fourier','extra','quart']:
 vals=[]
 for host in hosts:
  s=receipt(host+'.'+job)
  source(P('src',('fourier' if job=='extra' else job)+'.cpp'),s)
  for key in re.findall(r'^[a-f0-9]{64}  ([^ \n]+)$',s,re.M):
   if key.endswith('.txt') or key.endswith('.rat'):
    if job!='inputs':match(P('data',key),s)
  if job=='inputs':
   for p in P('vertex/nodes').rglob('*'):
    if p.is_file() and p.name not in ['n','high']:match(p,s)
   assert all('checked '+b+' beta 2430 exact-to-upper 9916 LR 5 7' in s for b in ('256','512'))
  if host=='nodeB':
   assert '\n1600000\n' in s
   peak=max(peak,max(map(int,re.findall(r'Maximum resident set size \(kbytes\): (\d+)',s))))
  if job in ['inputs','fourier','extra','quart']:continue
  parts=re.split(r'^(?:bits|precision) (?:256|512)[^\n]*\n',s,flags=re.M)
  assert len(parts)==3 and re.findall(r'^(?:bits|precision) (\d+)',s,re.M)==['256','512']
  for t in parts[1:]:
   vals.append([v for v in t.splitlines() if v.startswith(tuple(x+' ' for x in 'cell aux strip gain second fusion su2 recoupling shell radius rate add reject probe end majorants polymer pages'.split()))])
 if vals:
  assert vals[0] and all(x==vals[0] for x in vals),job
  if job=='lift':assert vals[0][-2:]==['rate 2 6013444058 551358','rate 3 6013444058 1129314']
 print(job,'OK')
assert peak<3000000
print('nodeB max measured KiB',peak)
for p,v in [*output(hosts),*output(hosts,True),*quart(hosts)]:assert p.read_text()==v
s=receipt('vertex.log')
for p in [*P('vertex/engine').glob('*.cpp'),*P('vertex/engine').glob('*.hpp'),P('vertex/node.sh'),P('src/pat.hpp'),P('src/col.hpp'),P('vertex/nodes/2430/high')]:match(p,s)
z=re.findall(r'^artifact (\S+) (\S+) (\S+)$',s,re.M)
assert len(z)==6
for n,h,v in z:
 p=P('data/2430-'+n)
 assert digest(p)==h and gzip.decompress(base64.b64decode(v))==p.read_bytes()
s=P('logs/replay.layer').read_text()
assert 'cleaned nodeC' in s and 'RuntimeWarning' not in s
for k,z in re.findall(r'^data (\S+) (\S+)$',s,re.M):
 if k.startswith('z442_'):continue
 a=json.loads(gzip.decompress(base64.b64decode(z)));a.pop('time',None)
 assert a==json.loads(P('layer/inputs',k).read_text())
os.chdir('layer')
assert pack()==P('../data/overlaps.txt').read_text() and aux()==P('../data/aux.txt').read_text()
os.chdir('..')
assert P('logs/guards256').read_bytes()==P('logs/guards512').read_bytes()
assert P('logs/low256').read_bytes()==P('logs/low512').read_bytes()==P('data/lower.txt').read_bytes()
guards=P('logs/guards256').read_text().splitlines()
assert [l for l in guards if l.startswith('derivative ')]==[
 'derivative 1.016 3691','derivative 1.018 3695','derivative 1.02 3699',
 'derivative 1.024 3707','derivative 1.028 3715']
keys=['1.016','1.018','1.02','1.024','1.028','1.05','1.10','2.032','2.036','2.04','2.048','2.056']
assert len(guards)==17
assert [l.split()[1:3] for l in guards if re.fullmatch(r'weights \S+ (9|10) [a-f0-9]{64}',l)]==[
 [key,'9' if key.startswith('1.') else '10'] for key in keys]
rows=[]
for j,l0,tag in [('su2',1016000,'cell 2 '),('refined',2385391,'add ')]:
 lines=re.split(r'\n(?:bits|precision) 512',receipt('nodeA.'+j))[0].splitlines()
 a=[];l=l0
 for v in lines:
  if v.startswith(tag):
   x,y,c=map(int,v[len(tag):].split())
   if c>54300000000:break
   assert l==x<y and 0<c<=54300000000
   l=y;a.append((x,y,c))
 stop=next(v for v in lines if v.startswith(('cell 2 ' if j=='su2' else 'reject ')+str(l)+' '+str(l+1)+' '))
 expected={'su2':(305,54299724861,54299724861,54300889333),
           'refined':(72,54299865669,54298522175,54300422666)}
 assert (len(a),max(z[2] for z in a),a[-1][2],int(stop.split()[-1]))==expected[j]
 print(j,len(a),'closed cells',l0,l,'max',max(z[2] for z in a),'first miss',stop)
 rows.extend(a)
assert [x[1] for x in (rows[304],rows[-1])]==[1025049,2409227] and len(rows)==377
assert rows==[tuple(map(int,t)) for t in re.findall(r'\((\d+), (\d+), (\d+)\)',P('lean/Extra.lean').read_text())]
s=receipt('lean.log')
for p in P('lean').iterdir():
 if p.is_file():
  match(p,s)
  assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b',p.read_text())
assert 'version 4.37.1,' in s and all('Mutants.lean:' in l for l in s.splitlines() if ': error:' in l)
names=re.findall(r'#print axioms YM\.(\w+)',P('lean/Audit.lean').read_text())
starts=[(l.split()[1],j) for j,l in enumerate(P('lean/Mutants.lean').read_text().splitlines(),1) if l.startswith('theorem test_')]
validate('logs/lean.log',names,starts)
assert len(names)==106 and len(starts)==29
assert len(re.findall(r"^'YM\.[^']+' (?:depends on axioms: \[propext, Classical.choice, Quot.sound\]|does not depend on any axioms)$",s,re.M))==len(names)
if '--upstream' in sys.argv:
 for p,h in src.items():assert digest(P(p))==h,p
 print('upstream input inventory OK')
