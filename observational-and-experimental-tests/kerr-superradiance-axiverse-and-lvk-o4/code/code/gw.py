"""Exploratory predictive audit of archived GWOSC summaries, not a population likelihood."""
import csv,json,math,sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.stats import binomtest
if not __debug__:raise RuntimeError('Assertions required')
home=Path(__file__).resolve().parents[1]
def write(name,items):
    with open(home/name,'w') as f:
        out=csv.DictWriter(f,fieldnames=list(items[0]));out.writeheader();out.writerows(items)
def get(k):
    events=json.load(open(home/f'sources/GWTC-{k}.json'))['events']
    rows=[]
    for key,e in events.items():
        assert e['catalog.shortName']=='GWTC-'+k
        row=dict(release=k,event=e['commonName'],version=e['version'],p=e['p_astro'],snr=e['network_matched_filter_snr'])
        for col in ['mass_1_source','mass_2_source','chi_eff','final_mass_source']:
            for suffix in ['','_lower','_upper']:row[col+suffix]=e[col+suffix]
        row['why']='use'
        if any(row[t] is None for t in ['mass_1_source','mass_2_source','chi_eff','chi_eff_lower','chi_eff_upper']):row['why']='missing'
        elif row['mass_2_source']<=5:row['why']='m2'
        elif row['p'] is not None and row['p']<.9:row['why']='purity'
        if row['why']=='use':
            assert row['mass_1_source']>=row['mass_2_source'] and row['chi_eff_lower']<0<row['chi_eff_upper']
        rows.append(row)
    return rows
def stats(rows):
    x=np.array([r['chi_eff'] for r in rows])
    pos=sum(t['chi_eff']+t['chi_eff_lower']>1.e-10 for t in rows)
    neg=sum(t['chi_eff']+t['chi_eff_upper']< -1.e-10 for t in rows)
    return dict(n=len(x),median=float(np.median(x)),mean=x.mean(),sample_sd=x.std(ddof=1),
        within_01=int((abs(x)<=.1).sum()),within_02=int((abs(x)<=.2).sum()),above=pos,below=neg,
        covers0=len(x)-pos-neg,positive=int((x>0).sum()),negative=int((x<0).sum()),
        sign_symmetry_p=float(binomtest((x>0).sum(),(x!=0).sum()).pvalue))
def arrays(rows,noise):
    m1,m2,x,lo,hi=np.array([[r[k] for k in ('mass_1_source','mass_2_source','chi_eff','chi_eff_lower','chi_eff_upper')] for r in rows]).T
    return m1,m2,x,(hi-lo)*noise/(2*1.6448536269514722)
def moments(m1,m2,s,loc,sig,fac1=1.,fac2=1.):
    b1=m1*fac1/(m1+m2);weight2=m2*fac2/(m1+m2)
    return loc*(b1+weight2),s*s+sig**2*(b1*b1+weight2*weight2)
def fit(rows,noise):
    m1,m2,x,s=arrays(rows,noise)
    def obj(p):
        mean,v=moments(m1,m2,s,*p)
        return .5*np.sum(np.log(v)+(x-mean)**2/v)
    op=minimize(obj,[.06,.16],bounds=[(-.5,.5),(.005,.7)])
    assert op.success
    return op.x
def compare(train,test,noise=1,seed=20261230,reps=20000,save=False):
    loc,sig=fit(train,noise)
    m1,m2,x,s=arrays(test,noise)
    mu0,v0=moments(m1,m2,s,loc,sig)
    # A toy susceptibility window, not a replacement for binary evolution.
    anchor=next(r for r in csv.DictReader(open(home/'data/refined.csv')) if r['id']=='M33' and r['m']=='1')
    lo,hi=float(anchor['cf_low']),float(anchor['cf_high'])
    mods=[];params=[]
    for mass in np.logspace(-21,-10,221):
        al1=m1*mass*4.925490947e-6/6.582119569e-16
        al2=m2*mass*4.925490947e-6/6.582119569e-16
        a=(lo<=al1)&(al1<=hi);b=(lo<=al2)&(al2<=hi)
        if not (a|b).any():continue
        for frac in [.25,.5,.75]:
            pred,v=moments(m1,m2,s,loc,sig,1-frac*a,1-frac*b)
            mods.append((pred,v));params.append(dict(mu=mass,contraction=frac,n_hit=int((a|b).sum())))
    means,vs=np.array(mods).transpose(1,0,2)
    # delta log predictive score, expanded as A*x^2+B*x+C
    A=.5*(1/v0-1/vs);B=means/vs-mu0/v0
    C=.5*np.sum(np.log(v0/vs)+mu0**2/v0-means**2/vs,axis=1)
    def score(y):
        z=np.einsum('...i,ji->...j',y*y,A)+np.einsum('...i,ji->...j',y,B)+C
        assert np.isfinite(z).all()
        return z
    scores=score(x);i=int(np.argmax(scores))
    measured=max(0.,float(scores[i]))
    if save: write('results/gw_scan.csv',[dict(d,delta_nats=float(sc)) for d,sc in zip(params,scores)])
    rng=np.random.default_rng(seed)
    peaks=[];simcounts=[]
    for _ in range(reps//1000):
        z=rng.normal(mu0,np.sqrt(v0),(1000,len(x)))
        peaks.extend(np.maximum(0.,score(z).max(axis=1)))
        simcounts.extend((abs(z)<=.1).sum(axis=1))
    hits=int((np.array(peaks)>=measured).sum())
    diagnostics={}
    if save:
        # Keep the empirical set of spin medians in each reported error quartile.
        # This is an exchangeability stress test, not a physical null.
        groups=np.array_split(np.argsort(s,kind='stable'),4)
        counts=0
        for _ in range(reps//1000):
            ys=np.tile(x,(1000,1))
            for ix in groups:ys[:,ix]=rng.permuted(ys[:,ix],axis=1)
            counts+=int((np.maximum(0.,score(ys).max(axis=1))>=measured).sum())
        diagnostics['permutation_p']=(counts+1)/(reps+1)
        # Compare the selected hypothesis with the same model on a later release.
        fixed=params[i]
        holdout=keep(get('5.0'))
        assert not {r['event'] for r in holdout}&{r['event'] for r in test+train}
        a1,a2,xx,se=arrays(holdout,noise)
        def atten(u):
            y=u*fixed['mu']*4.925490947e-6/6.582119569e-16
            return 1-fixed['contraction']*((lo<=y)&(y<=hi))
        b1,weight2=atten(a1),atten(a2)
        q0,vv0=moments(a1,a2,se,loc,sig)
        q,vv=moments(a1,a2,se,loc,sig,b1,weight2)
        gain=lambda z:.5*np.sum(np.log(vv0/vv)+(z-q0)**2/vv0-(z-q)**2/vv,axis=-1)
        obs=float(gain(xx))
        exceed=sum(int((gain(rng.normal(q0,np.sqrt(vv0),(1000,len(xx))))>=obs).sum()) for _ in range(reps//1000))
        diagnostics['O4b_fixed']=dict(n=len(xx),hits=int(((b1<1)|(weight2<1)).sum()),delta_nats=obs,p=(1+exceed)/(reps+1))
        terms=x*x*A[i]+x*B[i]+.5*(np.log(v0/vs[i])+mu0**2/v0-means[i]**2/vs[i])
        assert abs(terms.sum()-measured)<1e-10
        diagnostics['top_event']=test[int(np.argmax(terms))]['event']
        diagnostics['top_contribution']=float(max(terms))
        write('results/gw_contributions.csv',[dict(event=r['event'],delta_nats=v) for r,v in zip(test,terms)])
    return dict(**diagnostics,train=len(train),test=len(test),fit_mean=loc,fit_sigma=sig,templates=len(mods),
                best=params[i],max_gain_nats=measured,conditional_p=(hits+1)/(reps+1),replicates=reps,
                null_count_01_025_50_975=np.quantile(simcounts,[.025,.5,.975]).tolist(),
                observed_count_01=int((abs(x)<=.1).sum()),seed=seed,error_multiplier=noise)
if __name__=='__main__':
    d={k:get(k) for k in ('2.1-confident','3-confident','4.0','4.1')}
    assert [len(v) for v in d.values()]==[54,35,129,140]
    write('data/gwosc.csv',sum(d.values(),[]))
    keep=lambda rows:[r for r in rows if r['why']=='use']
    base=d['2.1-confident']+d['3-confident']
    assert len({r['event'] for r in base+d['4.1']})==len(base)+len(d['4.1'])
    train=keep(base);test=keep(d['4.1'])
    report={k:stats(keep(v)) for k,v in d.items()}
    report.update(through3=stats(train),pooled=stats(train+test),main=compare(train,test,save=True),
                  oldrelease=compare(train,keep(d['4.0'])),half_errors=compare(train,test,.5),
                  no_pcut=compare(*[[r for r in rows if r['why'] in ['use','purity']] for rows in [base,d['4.1']]]))
    print(json.dumps(report,indent=2))
