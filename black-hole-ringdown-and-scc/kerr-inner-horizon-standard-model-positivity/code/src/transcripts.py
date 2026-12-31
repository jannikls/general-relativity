from assemble import Q,values,val
from credit_check import credits
from pathlib import Path
import hashlib,re
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
translation={}
for line in Path('records/source-translation.txt').read_text().splitlines():
 prior,published,name=line.split()
 assert sha(name)==published
 translation[name]=prior
def recorded(f): return translation.get(str(f),sha(f))
def log(n):return Path('logs/'+n+'.log').read_text()
def sources(n,path,replace=None):
 text=log(n)
 def rec(f):
  p=str(f)
  assert recorded(f)+'  '+(replace or p if f==path else p) in text,(n,p)
  for i in re.findall(r'^#include "([^"]+)"',f.read_text(),re.M):rec(f.parent/i)
 rec(path)
 assert sha('src/worker.sh')+'  src/worker.sh' in text or (n in ('sector','vertical') and '108c78380d8996c0f368c2dc38aa3dfd552b1afe5837c7903cbf09ff16969a8d  src/worker.sh' in text)
mapping={'part1-A':'core','part2-A':'core','part3-A':'core','low-A':'direct','high-A':'direct','next-A':'direct','fix-A':'fix','extend-A':'direct','short-B':'direct','g0-A':'group','follow-A':'group','rim-A':'extra','extra-B':'extra','refine-B':'extra','vertical':'vertical'}
for n,f in mapping.items():sources(n,Path('src/matter/'+f+'.cpp'))
for n in ('credit','sector'):sources(n,Path('src/gain/gain.cpp'))
for p in (256,512):
 assert all(a>=b for a,b in zip(credits(p),[2150000,2150000,2241000,2241000,2335000,2335000,2431000,2431000]))
for h in ('A','B','C'):
 n='closure-'+h;t=log(n)
 sources(n,Path('src/matter/close.cpp'))
 assert sha('data/closure.txt')+'  data/closure.txt' in t
 for p in (256,512):
  rows={}
  assert 'END closure '+str(p) in t
  for x in t.splitlines():
   if not x.startswith('ROW '+str(p)+' '):continue
   l=int(x.split()[2]);assert l not in rows
   rows[l]=[val(y)for y in re.findall(r'\[[^\]]+\]',x)]
   w,a,u,v=rows[l]
   assert 0<w<Q(143 if l<4000 else 267,1000)
   assert 0<a<Q(334 if l<4000 else 628,1000)
   assert u<Q(477 if l<4000 else 895,1000) and v<Q(763 if l<4000 else 1429,1000)
  assert sorted(rows)==list(range(3740,4280,20))
  for l,r in [(3740,4000),(4000,4280)]:
   print(h,p,l,r,'ceilings W P one three in billionths',*[-((-max(rows[i][j] for i in range(l,r,20))*10**9)//1) for j in range(4)])
 for job in ['patch','tube']:
  n=job+'-'+h
  t=log(n);sources(n,Path('src/profile/'+job+'.cpp'))
  assert 'END '+job+' 256' in t and 'END '+job+' 512' in t
  if job=='patch':
   results=re.findall(r'rank0 j=(\d).*? range (\[.*?\]) (\[.*?\]) tail',t)
   assert [j for j,_,_ in results]==list('124124')
   for j,a,b in results:
    l,r={'1':(933,3195),'2':(34282,45685),'4':(608454,1734350)}[j]
    assert Q(l,10**8)<val(a,-1) and val(b)<Q(r,10**8)
  else:
   assert len(re.findall(r'(?m)^skipped \d+ misses 0',t))==6
   for kind,budget in [('face',[-500,-700]),('tube',[2400,-700,-250])]:
    results=re.findall(kind+r' (\d).*? (\[.*?\])',t)
    assert len(results)==6*len(budget)
    for j,z in results:assert val(z)<Q(budget[int(j)],1000)
   values0=re.findall(r'matching error (\[.*?\])',t)
   assert len(values0)==6 and all(val(z)<Q(3641,10**14) for z in values0)
 print(h,'patch and full far matching PASS')
t=Path('records/formal.txt').read_text()
assert 'LIVE_REJECTIONS 18' in t and 'REJECTED 17\n' in t
assert 'WITNESSES_VERIFIED' in t and 'ALL 43 AXIOM REPORTS AND INTERFACE TESTS OK' in t
assert t.count('BUILD ')==19
for module,n in [('Bridge',24),('SmallSpin',19)]:
 names=re.findall('^theorem (\\w+)',Path('lean/'+module+'.lean').read_text(),re.M)
 assert len(set(names))==n
 for name in names:
  assert "'"+module+'.'+name+"'" in t
print('Formal record: 19 modules, 43 new results, 35 rejections')
print('PASS')
