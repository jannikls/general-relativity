"""Independently infer grid from jobs, integrate in integer coordinates, stratify errors."""
import csv,sys,math,statistics as st,collections as cc
from pathlib import Path
src,job=sys.argv[1:3]
raw=list(csv.reader(open(src)))
assert sorted(' '.join(t[:9]) for t in raw)==sorted(Path(job).read_text().splitlines())
assert len({r[8] for r in raw})==len(raw)
print('jobs',len(raw),'sweeps',sum(int(r[6])+int(r[7]) for r in raw))
theories=cc.defaultdict(set)
a={}
for r in raw:
 g,d,L,t,b,i=map(int,r[:6]);p,q,v=map(float,r[9:])
 assert (g,d,L,t,b,i) not in a and -1<=p<=1 and -1<=q<=1 and ((p+q)/2)**2<=v+1e-10
 a[g,d,L,t,b,i]=(p,q)
 theories[g,d].add(b)
n=1+max(int(r[5]) for r in raw)
orig=len(raw)==10560
summary={(int(r['N']),int(r['d']),round(float(r['beta'])*10000)):r for r in csv.DictReader(open('data/scan.summary'))}
brackets={(2,4):[21500,22500],(3,4):[54000,56000],(1,4):[9500,9750],(2,5):[15750,16000]}
cnt=0
for g,d in sorted(theories):
 def y(L,b,i,j):
  if not b:return 0
  return (a[g,d,L,L//2,b,i][j]-a[g,d,L,L,b,i][j])*math.comb(d,2)*L**d
 points=[0]+sorted(theories[g,d])
 z=[[[0.,0.] for _ in range(n)] for L in (2,4)]
 trap=0.;peak=0.;pos=[];neg=[]
 for idx in range(2,len(points),2):
  l,m,r=points[idx-2:idx+1]
  assert l+r==2*m
  for li,L in enumerate((2,4)):
   for i in range(n):
    for j in (0,1):
     v,w,x=[y(L,b,i,j) for b in (l,m,r)]
     z[li][i][j]+=(r-l)*(v+4*w+x)/60000
     trap+=(-1)**li*(r-l)*(v+2*w+x)/(40000*2*n)
  if (g,d,r) not in summary:continue
  cnt+=1; s=summary[g,d,r]
  f,h=[[st.mean(q) for q in t] for t in z]
  vals=[p-q for p,q in zip(f,h)]
  val=st.mean(vals);se=st.stdev(vals)/math.sqrt(n)
  hot,cold=vals[1::2],vals[::2]
  strat=math.sqrt((st.variance(hot)+st.variance(cold))/(2*n))
  peak=max(peak,abs(trap-val))
  if orig:
   for p,k in [(val,'delta'),(se,'seDelta'),(st.mean(f),'D1'),(st.mean(h),'D2'),(trap,'trapezoidDelta')]+[(v,'replicate'+str(i+1)) for i,v in enumerate(vals)]:
    assert math.isclose(p,float(s[k]),rel_tol=1e-8,abs_tol=1e-7),(p,s[k])
  if min(vals)>0:pos.append(r)
  if max(vals)<0:neg.append(r)
  if r in brackets[g,d] or r==points[-1]:
   halves=[st.mean(p[j]-q[j] for p,q in zip(*z)) for j in (0,1)]
   print(g,d,r,'delta,SE,stratifiedSE,hot,cold,early,late,trap,min,max,leave-one-out range',*[round(t,6) for t in (val,se,strat,st.mean(hot),st.mean(cold),*halves,trap,min(vals),max(vals),(n*val-max(vals))/(n-1),(n*val-min(vals))/(n-1))])
 print('last all positive, first all negative, max trap drift',pos[-1:] or None,neg[:1] or None,peak)
 if orig:assert [pos[-1],neg[0]]==brackets[g,d]
print('points',cnt)
assert cnt==113
