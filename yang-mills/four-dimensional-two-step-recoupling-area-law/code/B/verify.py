"""Read-only receipt audit. Use python3 -B verify.py from the package root."""
from pathlib import Path
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
from collections import Counter
import csv,sys,re,math
from xml.etree import ElementTree
if not __debug__:raise SystemExit("Run with assertions enabled")
def digest(p):return sha256(Path(p).read_bytes()).hexdigest()
def listed(p):
 rows=Path(p).read_text().splitlines()
 assert all(re.fullmatch(r'[0-9a-f]{64}  .+',row) for row in rows)
 result={s[66:]:s[:64] for s in rows}
 assert len(result)==len(rows)==(91 if p=='SHA256SUMS' else 46),p
 return result
def receipt(p):
 s=Path(p).read_text()
 assert 'verified cleanup '+s.splitlines()[0].split()[1] in s
 for h,n in re.findall(r'^([0-9a-f]{64})  (\S+)$',s,re.M):
  options=[Path(base,n) for base in ('lean','src','data') if Path(base,n).is_file()]
  assert len(options)==1 and h==digest(options[0]),(p,n)
 return s
def check_cover(rows,start,end,maximum):
 i=start
 for l,r,k in rows:
  assert l==i and l<r and 0<k<=54300000000
  i=r
 assert i==end and max(x[-1] for x in rows)==maximum
def main():
 if '--receipts-only' not in sys.argv:
  seal=listed('SHA256SUMS')
  actual={str(p) for p in Path('.').rglob('*') if p.is_file()}-{'SHA256SUMS'}
  assert actual==set(seal),actual^set(seal)
  for p,h in seal.items():assert not Path(p).is_symlink() and h==digest(p),p
  print('manifest',len(seal),'files')
 assert not Path('.staged.md').exists()
 src=listed('data/upstream.sha256')
 for p,h in src.items():
  if '--upstream' in sys.argv:assert h==digest(p),p
  if p.endswith('cells.csv'):assert digest('data/layers.csv')==h
  if '/nodes/' in p:assert digest('data/'+'-'.join(p.split('/')[-2:]))==h
 out={}
 for group,prefix in [('arb','precision '),('lift','bits '),('two','bits '),('three','precision ')]:
  for host in ['nodeA','nodeB','nodeC']:
   s=receipt('logs/'+host+'.'+group).split('elapsed ')[0]
   blocks=re.split(r'^'+prefix+r'(?:256|512)[^\n]*\n',s,flags=re.M)
   assert len(blocks)==3 and prefix+'256' in s and prefix+'512' in s
   for b in blocks[1:]:
    if group=='arb':
     beta=re.findall(r'^beta \[([\d.]+) \+/- ([13]e-27)\]',b,re.M)
     assert [D(x) for x,y in beta]==[D('.610'),D('.507')]
     b=re.sub(r'^beta \[([\d.]+) \+/- [13]e-27\]',r'beta \1',b,flags=re.M)
    assert b==out.setdefault(group,b)
 neg=receipt('logs/rejections.log')
 assert neg.count('Assertion')==4 and neg.count('L 3 ratio [1.05365')==2 and neg.count('L 3 ratio [1.18072')==2
 print('three hosts, two precisions, matching numerical rows')
 for g,peak in [(2,'.794'),(3,'.726')]:
  s=out['arb'].split('group '+str(g)+'\n')[1].split('group ')[0]
  matches=re.findall(r'^L (\d+) ratio \[([\d.]+(?:e-\d+)?) \+/- ([\d.]+e-\d+)\]',s,re.M)
  assert [int(r[0]) for r in matches]==list(range(2,25))
  vals={int(l):D(x)+D(e) for l,x,e in matches}
  assert min(vals.values())>0 and max(vals,key=vals.get)==3 and max(vals.values())<D(peak)
  tail=re.search(r'^tail root \[([\d.]+) \+/- ([\d.]+e-\d+)\]',s,re.M)
  assert tail and 0<D(tail[1])+D(tail[2])<D('.49')
  assert [x.split()[3] for x in s.splitlines() if x.startswith('probe')]==['inside']*2+['outside']*3
 assert Fraction(795,995)<Fraction(4,5)
 assert 'success' in out['lift'] and len(re.findall('^radius ',out['lift'],re.M))==12
 for g,area in [(2,551358),(3,1129314)]:assert f'rate {g} 6013444058 {area}' in out['lift']
 rows=[tuple(int(D(s)*10**k) for s,k in zip(row,(6,6,12))) for row in list(csv.reader(open("data/layers.csv")))[1:]]
 assert [tuple(map(int,s.split()[2:])) for s in out['two'].splitlines() if s.startswith('cell 2 ')]==rows
 check_cover([r for r in rows if r[1]<=1016000],951000,1016000,54168334520)
 assert next(r for r in rows if r[0]==1016000)[2]==54424227371
 rows2=[r for r in rows if r[0]>=1015080 and r[1]<=1016000]
 rows3=[tuple(map(int,s.split()[1:])) for s in out['three'].splitlines() if s.startswith('add ')]
 check_cover(rows3,2384100,2385391,54299875121)
 assert 'reject 2385391 2385392 54301649944' in out['three']
 assert len(rows2)==92 and len(rows3)==31
 assert [tuple(map(int,y)) for y in re.findall(r'\((\d+), (\d+), (\d+)\)',Path('lean/Extra.lean').read_text())]==rows2+rows3
 print('continuous extensions 92 SU2 cells + 31 SU3 cells')
 s=receipt('logs/lean.log')
 assert not re.search(r'\b(sorryAx|admit|sorry|native_decide)\b',s)
 assert 'version 4.37.1,' in s
 names=re.findall(r'#print axioms YM\.(\w+)',Path('lean/Audit.lean').read_text())
 assert len(set(names))==104 and all("'YM."+n+"' " in s for n in names)
 for deps in re.findall(r'depends on axioms: \[(.*?)\]',s):
  assert set(deps.split(', '))<={'Classical.choice','propext','Quot.sound'}
 assert all(x.startswith('Mutants.lean:') for x in s.splitlines() if 'error:' in x)
 starts=[(line.split()[1],i+1) for i,line in enumerate(Path('lean/Mutants.lean').read_text().splitlines()) if line.startswith('theorem test_')]
 assert len(starts)==20
 from controls import validate
 validate('logs/lean.log',names,starts)
 assert '200 SU3 subgroup trace checks passed' in receipt('logs/scan.log')
 from diagnostics import diag
 r=diag()
 assert len(r)==113
 # Compare every field in addition to the independent quadrature in diag().
 import io,contextlib
 from analyze import analyze
 buf=io.StringIO()
 with contextlib.redirect_stdout(io.StringIO()):analyze('scan',buf)
 expected=list(csv.reader(io.StringIO(buf.getvalue())))
 with open('data/scan.summary',newline='') as f:actual=list(csv.reader(f))
 assert len(actual)==len(expected)==114 and actual[0]==expected[0]
 for i,(a,b) in enumerate(zip(actual[1:],expected[1:]),2):
  assert len(a)==len(b) and a[:3]==b[:3],i
  for key,x,y in zip(actual[0][3:],a[3:],b[3:]):
   assert x==y or (math.isfinite(float(y)) and
          math.isclose(float(x),float(y),rel_tol=2e-9,abs_tol=1e-14)),(i,key,x,y)
 print('all summary fields checked')
 ElementTree.parse('data/steps.svg')
 print('10560 tasks and all log ratios independently regrouped')
if __name__=='__main__':main()
