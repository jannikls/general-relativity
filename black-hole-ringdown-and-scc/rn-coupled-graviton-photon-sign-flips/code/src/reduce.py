from pathlib import Path
import re,sys
from flint import arb,ctx
if not __debug__:
 raise SystemExit("verification requires assertions, disable -O and PYTHONOPTIMIZE")
ctx.prec=256
root=Path('data')
angular={}
for f in [root/'seriesC.tsv',root/'extras.tsv']:
 for line in f.read_text().splitlines():
  if line.startswith("Q"):continue
  q,n,p,*v=line.split('\t')
  if int(p)==256:angular[q]=(int(n),arb(v[7]))
for q in sys.argv[1:]:
 n,tail=angular[q]
 scalar=q.startswith('0.965')
 edges,panels,err={},arb(0),arb(0)
 edge,=[*root.glob('*/edge-'+q+'.log')]
 for line in edge.read_text().splitlines():
  u,l,t,j,pair=line.split(maxsplit=4)
  k=int(l),int(t)
  v=re.findall(r'\[[^\]]+\]',pair)
  assert u==q and len(v)==2 and k not in edges
  assert all(arb(z).is_finite() and arb(z)>0 for z in v)
  edges[k]=int(j)
  err+=sum(arb(z) for z in v)
 required={(l,t) for l in range(0 if scalar else 1,n) for t in ([0] if scalar else ([1] if l==1 else [1,2]))}
 assert required==edges.keys()
 stop={'0.992':10,'0.96':12,'0.93':12}.get(q,12 if scalar else 11 if q.startswith('0.987') else 13)
 num=0
 for (l,t),j in sorted(edges.items()):
  last={'0.992':5,'0.96':5,'0.93':6}.get(q,9 if scalar else 7 if q.startswith('0.987') else 13)
  if l>last:
   assert j==99
   continue
  if q=='0.992': start=[None,0,2,3,3,5][l]
  elif len(q)<=6: start=l
  else: start=[-12,-2,0,3][l] if l<4 else min(l+1,10)
  assert j==start
  first={(2,2):0,(3,2):2}.get((l,t),j) if q=='0.992' else j
  bits=256 if (q=='0.992' and l==5 or q.startswith('0.987') or scalar and l<7) else 512
  f,=[*root.glob(f'*/{q}-{l}-{t}.log')]
  S=arb(0)
  lines=f.read_text().splitlines()
  assert len(lines)==stop-first
  for index,line in enumerate(lines,first):
   u,m,w,b,r,i,d,val=line.split(maxsplit=7)
   assert u==q and (int(m),int(w))==(l,t) and int(i)==index and r=='.0009765625' and int(b)==bits
   assert 0<int(d)<=2500 and int(d)%8==0 and arb(val).is_finite()
   if index<start:continue
   assert index==j
   S+=arb(val);j+=1;num+=1
  assert j==stop,(q,l,t,j,stop)
  panels+=S
  print(q,l,t,S.str(17))
 total=panels+arb(0,(err+tail).upper())
 print('TOTAL',q,num,'panels',panels.str(18),'edges',err.str(8),'angular',tail.str(8),'flux',total.str(17),'sign',int(total>0)-int(total<0),flush=True)
 assert int(total>0)-int(total<0)=={'0.93':-1,'0.96':1,'0.992':-1,'0.93843404816':-1,'0.93843404825':1,'0.98780448535':1,'0.98780448544':-1,'0.96502052040':1,'0.96502052049':-1}[q]
