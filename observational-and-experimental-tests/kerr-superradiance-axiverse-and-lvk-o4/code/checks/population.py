"""Alternative GWOSC calculation. Direct normal log densities, profile likelihood and new nulls."""
import csv,json,math,statistics
from collections import Counter
import numpy as np
from scipy.special import ndtri
from scipy.optimize import minimize_scalar
from scipy.stats import binom
def catalog(tag):
 return json.load(open('sources/GWTC'+('-'+tag if tag else '')+'.json'))['events']
def reason(d):
 if None in [d.get(k) for k in ('chi_eff_lower','chi_eff_upper','chi_eff','mass_2_source','mass_1_source')]:return 'missing'
 if d['mass_2_source']<=5:return 'm2'
 if d['p_astro'] is not None and d['p_astro']<.9:return 'purity'
 assert d['chi_eff_lower']<0<d['chi_eff_upper']
 return 'use'
used={}
table=iter(csv.DictReader(open('data/gwosc.csv')))
mapping={'event':'commonName','p':'p_astro','snr':'network_matched_filter_snr'}
for tag in ['2.1-confident','3-confident','4.0','4.1','5.0']:
 records=list(catalog(tag).values())
 print(tag,len(records),Counter(map(reason,records)),'no p_astro',sum(q['p_astro']==None for q in records))
 used[tag]=[d for d in records if reason(d)=='use']
 for d in records:
  assert d['catalog.shortName']=='GWTC-'+tag
  if tag=='5.0':continue
  r=next(table)
  assert r.pop('why')==reason(d) and r.pop('release')==tag
  for f,val in r.items():
   actual=d[mapping.get(f,f)]
   assert val==('' if actual is None else str(actual))
assert next(table,None)==None
train=used['2.1-confident']+used['3-confident']
A,B=used['4.1'],used['5.0']
assert [len(x) for x in (train,A,B)]==[64,84,97]
names=lambda x:set(d['commonName'] for d in x)
assert len(names(train+A+B))==245
print('v4.0 vs 4.1 eligible overlap',len(names(A)&names(used['4.0'])))
print('O4b GW250114 count',sum(d['commonName'].startswith('GW250114') for d in B))
rem=[float(r['chif']) for r in csv.DictReader(open('data/gw_remnants.csv')) if float(r['m2'])>5]
print('remnants >5',len(rem),statistics.median(rem))
x=np.array([r['chi_eff'] for r in train+A])
print('pooled',len(x),np.median(x),sum(abs(x)<=.1),sum(x>0),sum(x<0),2*binom.cdf(sum(x<0),sum(x!=0),.5))
def fields(events):
 mass=np.array([(r['mass_1_source'],r['mass_2_source']) for r in events])
 weight=mass/mass.sum(axis=1,keepdims=True)
 y=np.array([r['chi_eff'] for r in events])
 s=np.array([r['chi_eff_upper']-r['chi_eff_lower'] for r in events])/(2*ndtri(.95))
 return mass,weight,y,s
_,wt,yt,st=fields(train)
def profile(sigma,details=False):
 var=st**2+sigma**2*(wt**2).sum(axis=1)
 mu=np.average(yt,weights=1/var)
 if details:return mu
 return np.sum(np.log(var)+(yt-mu)**2/var)
sig=minimize_scalar(profile,bounds=(.005,.7),method='bounded',options={'xatol':1e-13}).x
loc=profile(sig,True)
print('profile fit',loc,sig)
# Freeze the stated illustrative template, in dimensionless units.
def model(events,grid):
 mass,wt,x,s=fields(events)
 direct=mass*4.925490947e-6/6.582119569e-16
 params=[(0.,0.,0)];weights=[wt]
 for energy,frac in grid:
  u=energy*direct
  affected=(u>=0.026047233872831747)&(u<=0.2750851775870328)
  if affected.any():
   params.append((energy,frac,int(affected.any(axis=1).sum())))
   weights.append(wt*np.where(affected,1-frac,1.))
 coeff=np.array(weights)
 pred=loc*coeff.sum(axis=-1)
 noise=np.sqrt(s**2+sig**2*np.sum(coeff**2,axis=-1))
 def evaluate(samples,terms=False):
  ll=-np.log(noise)-0.5*((samples[...,None,:]-pred)/noise)**2
  diff=ll[...,1:,:]-ll[...,:1,:]
  if terms:return diff
  return diff.sum(axis=-1)
 return x,s,params[1:],pred[0],noise[0],evaluate
grid=[(10.**(i/20),c/4) for i in range(-420,-199) for c in (1,2,3)]
x,s,params,avg,sd,score=model(A,grid)
observed=score(x);k=observed.argmax();stat=observed[k]
win=params[k];print('scan',len(params),'best',win,'gain',stat)
terms=score(x,True)[k]
print('top event',A[terms.argmax()]['commonName'],max(terms),'drop best contributor and rescan',max(observed-score(x,True)[:,terms.argmax()]))
assert len(params)==144 and abs(stat-3.24538828)<1e-5
reps=20000
rng=np.random.default_rng(20261230)
def count(samples,fn,threshold):
 return sum(np.count_nonzero(fn(v).max(axis=-1)>=threshold-1e-12) for v in np.split(samples,200))
def result(n):return (n+1)/(reps+1)
draws=rng.normal(size=(reps,len(x)))*sd+avg
print('parametric p',result(count(draws,score,stat)),'central counts',np.quantile((abs(draws)<=.1).sum(axis=1),[.025,.975]),sum(abs(x)<=.1))
def shuffle(rng,groups):
 n=0
 for batch in range(20):
  mat=np.broadcast_to(x,(1000,len(x))).copy()
  for g in groups:mat[:,g]=rng.permuted(mat[:,g],axis=1)
  n+=sum(np.count_nonzero(score(v).max(axis=-1)>=stat-1e-12) for v in np.split(mat,10))
 return n
order=np.argsort(s,kind='stable')
hits=shuffle(rng,np.split(order,4))
print('permutation hits',hits,'p',result(hits),'MC_SE',math.sqrt(result(hits)*(1-result(hits))/reps))
assert hits==4233
y,ss,pars,bmean,bsd,fixed=model(B,[win[:2]])
hold=float(fixed(y)[0])
print('O4b',len(y),pars,hold,'upper tail',result(count(rng.normal(size=(reps,len(y)))*bsd+bmean,fixed,hold)))
assert abs(hold+4.8376483)<1e-5
contrib=fixed(y,True)[0]
worst=contrib.argmin()
print('O4b most negative event',B[worst]['commonName'],contrib[worst],'range after dropping any one event',min(hold-contrib),max(hold-contrib))
for bins in (1,2,4,7):
 print('alternative independent seed, error strata',bins,'p',result(shuffle(np.random.default_rng(39182),np.array_split(order,bins))))
print('PASS independent GW analysis')
