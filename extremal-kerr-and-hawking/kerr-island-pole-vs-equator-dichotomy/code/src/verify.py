"""Read-only integrity and cross-comparison of stored run outputs. Python standard library."""
import re,hashlib,math,json
from decimal import Decimal as D,getcontext
from pathlib import Path
if not __debug__:
 raise RuntimeError("Run with assertions enabled")
getcontext().prec=100
root=Path(__file__).resolve().parents[1]
e=root/'evidence'
def lines(name):return (e/name).read_text().splitlines()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for row in lines('inputs.sha256'):
 digest,name=row.split()
 p=root.parent/'notes'/name
 if p.exists():assert sha(p)==digest
print('Adjacent input hashes verified where available.')
assert len(lines('grid.txt'))==160 and len(lines('moments.txt'))==5313
assert len(lines('leaver.txt'))==24
assert all('overlaps True' in row for row in lines('leaver.txt'))
print('Leaver peak absolute fractional discrepancy',max(abs(float(x.split()[-1])) for x in lines('leaver.txt')))
assert len(lines('mutations_checked.txt'))==33 and all(int(x.split()[-1])>=1 for x in lines('mutations_checked.txt')[:-1])
lean='\n'.join(lines('lean.log'))
assert 'Control exit 0' in lean and 'sorryAx' not in lean and 'Lean (version 4.37.1' in lean
names=re.findall(r"'([\w.]+)' depends on axioms: \[(.*?)\]",lean)
expected=set(re.findall(r'#print axioms ([\w.]+)',(root/'formal/Audit.lean').read_text()))
assert len(expected)==41 and {name for name,_ in names}==expected
assert len(lines('mutation_map.tsv'))==32
assert [r.split()[1:4] for r in lines('mutation_map.tsv')]==[r.split()[:3] for r in lines('mutations_checked.txt')[:-1]]
assert all(set(ax.split(', '))<={'propext','Quot.sound','Classical.choice'} for _,ax in names)
for s in (root/'formal').glob('*.lean'):assert not re.search(r'\b(sorry|axiom|admit|native_decide)\b',s.read_text())
assert len(lines('geometry.txt'))==25 and all(s.endswith(' 0') for s in lines('geometry.txt'))
print('Lean 41 named declarations, 32 rejected variants, 25 symbolic checks.')
def interval(v):
 if ']e-12' in v:
  a,b=v[1:].split(']')[0].split(',');return D(a)*D('1e-12'),D(b)*D('1e-12')
 a,b=v[1:-1].split(' +/- ');return D(a)-D(b),D(a)+D(b)
def overlap(x,y):
 assert x[0]==y[0] and len(x)==len(y)
 for r,t in zip(x[1:],y[1:]):
  if r==t:continue
  l,h=interval(r);u,v=interval(t);assert max(l,u)<=min(h,v)
def sign(x):
 l,h=interval(x);return 1 if l>0 else -1 if h<0 else 0
central=lines('darwin.band.512');endpoint=lines('darwin.end.512')
assert len(central)==25 and len(endpoint)==36
for rows,deck,counts in [(central,'bands.txt',[6216,2672,2688,1912,2136,6648,9000,2264]),
                         (endpoint,'endpoints.txt',[4032,4048,1912,1912,2136,2136,6640,6648,8976,9000,2264,2264])]:
 jobs={}
 keys=[]
 assert len(lines(deck))==len(counts)
 for spec,n in zip(lines(deck),counts):
  tag,a,mask,L,g=spec.split()
  assert tag not in jobs
  jobs[tag]=n
  for field,bits in [('scalar',1),('weyl',2),('photon',4),('grav',8),('pg',12),('light',14),('full',15)]:
   if int(mask)&bits==bits:keys.append(f'{tag} {a} {field} {L} {g} {n}')
 assert [r.split('\t')[0] for r in rows]==keys
 print('Direct quadrature nodes per complete run',sum(jobs.values()),jobs)
for row in central+endpoint:
 key,pole,eq=row.split('\t')[0],row.split('\t')[2],row.split('\t')[3]
 task,spin,field,*_=key.split()
 match={'A':'pg','D':'grav','E':'photon','F':'light','G':'full','H':'scalar','P':'pg','B':'pg','C':'pg'}
 if task=='A' and field=='scalar':assert sign(row.split('\t')[4])==-1
 if field!=match[task[0]]:continue
 if len(task)==2:want=(-1,-1) if task[1]=='0' else (1,1)
 elif task in ['B','C']:want=(-1,-1) if task=='B' else (1,1)
 else:want=(-1,1) if field in ['photon','scalar'] else (1,-1)
 assert (sign(pole),sign(eq))==want
def check_response(rows):
 # These regression tests also apply to fresh output before sealing.
 data={r.split('\t')[0]:r.split('\t')[1:] for r in rows}
 fields=['scalar','photon','grav','pg','light','full']
 labels={f+' '+k for f in fields for k in ('HE','QA')}
 angles={f+' '+k+' '+a for f in fields for k in ('Q','D')
         for a in ('0.500000','0.850000','0.871800','0.872700','0.873700','0.900000','0.950000')}
 assert len(data)==len(rows)==97 and set(data)==labels|angles|{'scalar exclusion'}
 assert sign(data['scalar exclusion'][0])==-1
 for key in angles:
  if ' Q ' in key:assert sign(data[key][2])==-1
 mixed=data['pg D 0.872700']
 assert (sign(mixed[0]),sign(mixed[1]),sign(mixed[4]))==(1,-1,1)
 table=lines('numeric.csv')[1:]
 assert len(table)==12 and {' '.join(r.split(',')[:2]) for r in table}==labels
 for row in table:
  f,k,*approx=row.split(',')
  pole,sp,area,eq,se,da=data[f+' '+k]
  orient=-1 if f in ('scalar','photon') else 1
  assert sign(da)==1 and sign(sp)==sign(se)==orient
  roots=list(map(interval,(pole,area,eq)))
  assert len(approx)==3
  # Independent spline on sampled displacements, so allow a small difference.
  for (l,h),x in zip(roots,approx):
   assert 0<l<=h<1 and max(abs(l-D(x)),abs(h-D(x)))<D('5e-8')
  first,mid,last=roots[::orient]
  assert first[1]<mid[0] and mid[1]<last[0]
for host in ('darwin','linuxA','linuxB'):
 for prec in (256,512):
  def read(what):return lines(f'{host}.{what}.{prec}')
  assert read('point')==lines('darwin.point.512') and len(read('point'))==24
  assert read('transfer')==lines('darwin.transfer.512') and len(read('transfer'))==16
  r=read('response');check_response(r)
  for x,y in zip(r,lines('darwin.response.512')):overlap(x.split('\t'),y.split('\t'))
  band=read('band')+(read('extra') if host=='linuxB' else [])
  assert band==central
  path=e/f'{host}.end.{prec}'
  ext=read('end') if path.exists() else []
  assert len(ext)=={('linuxA',512):15,('linuxB',512):0}.get((host,prec),36) or len(ext)==36
  assert ext==endpoint[:len(ext)]
  if host=='darwin' or prec==256:assert len(ext)==36
  transcript=(root/'records'/(host+'.log')).read_text().splitlines()
  for name,expected_rows in [('point',read('point')),('response',r),('transfer',read('transfer')),('band',central)]:
   start=f'START {host} {name} {prec}'
   end=f'MATCH {name} {prec}'
   assert transcript.count(start)==transcript.count(end)==1
   assert transcript[transcript.index(start)+1:transcript.index(end)]==expected_rows,(host,prec,name)
  print(host,prec,'point 24, response 97, transfer 16, central 25, supplemental rows',len(ext))
assert len(list((root/'literature').glob('*.json')))>0
for s in (root/'literature').glob('*.json'):
 q=json.loads(s.read_text());assert len(q['rows'])==q['total']
print('INSPIRE snapshots internally consistent.')
for f in root.glob('*.md'):
 for rel in re.findall(r'\]\(([^)]+)\)',f.read_text()):
  if not rel.startswith('https://'): assert (root/rel).exists(),(f,rel)
proof=(root/'records/proofs.log').read_text()
assert 'Lean (version 4.37.1,' in proof and 'controls OK' in proof
assert 'sorryAx' not in proof
verified=re.findall(r"'([\w.]+)' depends on axioms: \[(.*?)\]",proof)
assert {name for name,_ in verified}==expected
assert all(set(ax.split(', '))<={'propext','Quot.sound','Classical.choice'} for _,ax in verified)
assert [int(i) for i in re.findall(r'^rejected (\d+) [1-9]\d*$',proof,re.M)]==list(range(32))
assert [r for r in (root/'records/supplement.log').read_text().splitlines() if '\t[' in r and not r.startswith('W ')]==endpoint
print('Full central transcript streams, supplemental repeat, proof replay and document links verified.')
manifest=root/'SHA256SUMS'
if manifest.exists():
 entries=manifest.read_text().splitlines()
 assert all(re.fullmatch(r'[0-9a-f]{64}  [^\\\\]+',r) and not Path(r[66:]).is_absolute() and '..' not in Path(r[66:]).parts for r in entries)
 assert len(entries)==len({r[66:] for r in entries})
 assert all(sha(root/r[66:])==r[:64] for r in entries)
 assert set(r[66:] for r in entries)=={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p!=manifest}
 print('SHA256SUMS verified, files',len(entries))
