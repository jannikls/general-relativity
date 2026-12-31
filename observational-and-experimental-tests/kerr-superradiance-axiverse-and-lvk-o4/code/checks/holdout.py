"""Direct fixed-model decomposition from the archived training fit, without a new fit."""
import json, csv, math
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
cfg=json.load(open('results/gw.json'))['main']
fit=cfg['fit_mean'],cfg['fit_sigma']
win=cfg['best']
anchor=next(r for r in csv.DictReader(open('data/refined.csv')) if r['id']=='M33' and r['m']=='1')
lo,hi=map(float,(anchor['cf_low'],anchor['cf_high']))
def term(r):
 m=[r['mass_1_source'],r['mass_2_source']]
 x=r['chi_eff']
 s=(r['chi_eff_upper']-r['chi_eff_lower'])/(2*1.6448536269514722)
 hit=[int(lo<=a*win['mu']*4.925490947e-6/6.582119569e-16<=hi) for a in m]
 def prediction(f):
  b=[v*(1-f*h)/sum(m) for v,h in zip(m,hit)]
  mean=fit[0]*sum(b)
  v=s*s+fit[1]**2*sum(t*t for t in b)
  return mean,math.sqrt(v),-(math.log(v)+(x-mean)**2/v)/2
 u,p,a=prediction(0)
 v,q,b=prediction(win['contraction'])
 return dict(event=r['commonName'],m1=m[0],m2=m[1],chi=x,noise=s,primary=hit[0],secondary=hit[1],
             mean_base=u,sd_base=p,mean_alt=v,sd_alt=q,delta_nats=b-a)
rows=[]
for e in json.load(open('sources/GWTC-5.0.json'))['events'].values():
 if any(e[k] is None for k in ('mass_1_source','mass_2_source','chi_eff','chi_eff_lower','chi_eff_upper')):continue
 if e['mass_2_source']>5 and (e['p_astro'] is None or e['p_astro']>=.9):rows.append(term(e))
s=sum(r['delta_nats'] for r in rows)
t=min(rows,key=lambda r:r['delta_nats'])
assert len(rows)==97 and sum(bool(r['primary'] or r['secondary']) for r in rows)==27
assert abs(s-cfg['O4b_fixed']['delta_nats'])<1e-10
assert t['event']=='GW241011_233834' and abs(t['delta_nats']+4.5686)<1e-5
assert max(s-r['delta_nats'] for r in rows)<0
p=Path('data/holdout.csv')
if p.exists():
 old=list(csv.DictReader(p.open()))
 assert len(old)==len(rows)
 for a,b in zip(old,rows):
  assert a['event']==b['event']
  assert all(abs(val-float(a[k]))<1e-10 for k,val in b.items() if k!='event')
else:
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('O4b',s,t,s-t['delta_nats'])
