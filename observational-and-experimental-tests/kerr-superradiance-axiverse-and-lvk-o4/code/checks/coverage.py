"""Exact rational unions and independent checks of budgets, floors and times."""
from fractions import Fraction as F
import csv,math,json,collections
read=lambda f:list(csv.DictReader(open(f+'.csv')))
systems={r['id']:r for r in read('data/cases')}
intervals=read('results/certified_intervals')
groups=collections.defaultdict(list)
for tag in ('strip','extra_strip','dd_strip','tiles'):
 for line in open('logs/runA_'+tag+'.jsonl').readlines()[1:]:
  d=json.loads(line)
  if d['bits']!=512:continue
  mid=F(d['alpha']);hw=1/F(50000*d['width_divisor'])
  groups[d['id'],int(d['m'])].append((mid-hw,mid+hw,F(d['wi_floor'])))
assert len(groups)==len(intervals)==42 and sum(map(len,groups.values()))==242
objects=set();margins=[]
for r in intervals:
 i=r['id'];m=int(r['m']);p=sorted(groups.pop((i,m)));data=systems[i]
 objects.add({'CygAlt':'Cyg','CygShort':'Cyg','M33low':'M33','DDlo':'M87','DDhi':'M87'}.get(i,i))
 assert len(p)==int(r['tiles'])
 left,right=p[0][0],p[-1][1]
 assert left==F(r['alpha_lo']) and right==F(r['alpha_hi'])
 assert all(a[1]>=b[0] for a,b in zip(p,p[1:]))
 floor=F(r['wi_floor'])
 assert floor==min(t[2] for t in p)
 M=F(data['M']);d=F(data['delta']);g=M*F('4.925490947e-6');yr=31557600
 assert left*F('6.582119569e-16')<F(r['mu_lo_eV'])*g<F(r['mu_hi_eV'])*g<right*F('6.582119569e-16')
 N=F('8.35e75')*M*M*d/m
 exponent=2*floor*yr*F(data['years'])/g
 margins.append((float(exponent)/math.log(N),i,m))
 for col in ['fa_no_collapse_GeV','fa_cycles_GeV']:
  critical=F('5e78')*(M/10)**2*(F(r[col])/F('1.22e19'))**2*(m+1)**4/right**3
  if col.startswith('fa_no'):assert critical>=N
  else:assert N>=critical>3 and exponent*critical/N>math.log(critical)
print('fast',len(intervals),'scenarios',len(set(r['id'] for r in intervals)),'distinct objects',len(objects),sorted(objects),'sectors',collections.Counter(r['m'] for r in intervals),'min floor/need',min(margins))
print('PASS 242 pieces, exact joins, directed eV, timing, 84 sufficient f thresholds')
