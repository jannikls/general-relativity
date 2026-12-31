"""Combine independent nets on the evidence scale and replay all optimizer fits."""
from refine import REFINE
from infer import *
import csv
R=Path('results')
def write(name,obj):
    (R/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def rows(name,data):
    with (R/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(data)
def read(host): return [json.loads(l) for l in (R/(host+'.jsonl')).read_text().splitlines()]
def summary(metrics):
    a=np.array([v['logz'] for v in metrics])
    assert len(a)==12 and np.isfinite(a).all()
    w=np.exp(a-logsumexp(a))
    return dict(logZ=logsumexp(a)-np.log(len(a)),se=w.std(ddof=1)*np.sqrt(len(w)),
                ESS=1/sum(p*p/v['ess'] for p,v in zip(w,metrics)))
def group(allruns,name,cap=.3):
    g=sorted([p for p in allruns if p['name']==name and p.get('cap',.3)==cap],key=lambda z:z['rep'])
    assert [v['rep'] for v in g]==list(range(12))
    return [p['metrics'] for p in g]
def posterior(m,g,tag='hd14'):
    a=np.array([z[tag]['logz'] for z in g])
    prob=np.exp(a-logsumexp(a))
    draws=np.vstack([z['samples'] if 'samples' in z else z[tag]['samples'] for z in g])
    x=draws[:,:-2]
    rank=draws[:,-2].astype(int)
    wt=np.repeat(prob/1024,1024)
    y,v=evalmodel(m,x,rank=rank)
    assert np.max(abs(ll(y)-draws[:,-1]))<1e-6 and np.all(v['valid']&(v['dneff']<.30))
    if tag=='perturbative': assert np.all(v['Pmax']<1)
    cols={k[0]:u for k,u in zip(bounds(m),x.T)}
    cols.update({k:np.broadcast_to(z,len(x)) for k,z in v.items() if k not in ('ul','valid')})
    cols['y2']=y[:,1]
    result={}
    for key,u in cols.items():
        ind=np.argsort(u)
        result[key]=np.interp([.05,.5,.95],wt[ind].cumsum(),u[ind]).tolist()
    if 'Pmax' in v:
        result['posterior_Pmax_under_1']=wt[v['Pmax']<1].sum()
        result['posterior_f14_supported']=wt[v['edge']>=F[13]].sum()
    return np.column_stack((draws,wt)),result
def main():
    orig=[run for h in HOSTS for run in read(h)]
    refined=read('refine')
    assert len(orig)==216 and len(refined)==120
    assert len(set(z['seed'] for z in orig+refined))==336
    fits=[p for h in HOSTS for p in json.loads((R/(h+'_fit.json')).read_text())]
    assert len(fits)==114
    best={};stats={};samples={};post={};evid=[];ranks=[]
    for m in MODELS:
        f=sorted([p for p in fits if p['name']==m],key=lambda p:p['rank'])
        ranked='thin' in m or 'relax' in m
        assert [p['rank'] for p in f]==(list(range(9)) if ranked else [2])
        for p in f:
            y,u=evalmodel(m,np.array([p['x']]),rank=p['rank'],exact=True)
            assert np.allclose(y[0],p['y'],rtol=1.e-9,atol=0) and abs(ll(y)[0]-p['ll'])<1e-7
            assert u['valid'][0] and u['dneff'][0]<.3
        best[m]=max(f,key=lambda p:p['ll'])
        origm=group(orig,m)
        gm=group(refined,m) if m in REFINE else origm
        strict=group(refined,m,.226) if m in REFINE else origm
        cur={}
        for tag in ['hd14','strict','perturbative','hd30','cp14','floor','hd5','noBudget','hd7']+(['all14','P01'] if m in ['md','hard'] else []):
            src=origm if tag=='noBudget' else strict if tag=='strict' else gm
            key='hd14' if tag=='strict' and m in REFINE else tag
            item=summary([z[key] for z in src])
            if tag in origm[0]:
                item['original']=summary([v[tag] for v in origm])
                item['pass_fraction']=np.mean([v[tag]['survive'] for v in origm])
                item['logZ_given_finite']=item['logZ']-np.log(item['pass_fraction'])
            cur[tag]=item
            ln=item['logZ']
            evid.append(dict(model=m,variant=tag,lnZ=ln,se_lnZ=item['se'],ESS=item['ESS'],
                delta_bh=ln-(stats.get('bh',cur).get(tag,stats.get('bh',cur)['hd14']))['logZ'],
                delta_pl=ln-(stats.get('pl',cur).get(tag,stats.get('pl',cur)['hd14']))['logZ'] if m!='bh' else None,
                original_finite_fraction=item.get('pass_fraction'),method='importance' if src is not origm else 'prior'))
        stats[m]=cur
        samples[m],post[m]=posterior(m,gm)
        if m in ['md','hard']: samples[m+'_P1'],post[m+'_P1']=posterior(m,gm,'perturbative')
        if ranked:
            rz=np.array([(z['hd14'] if 'rankZ' not in z else z)['rankZ'] for z in gm])
            Z=logsumexp(rz,axis=0)-np.log(12)
            for i,N in enumerate(RANKS):
                ranks.append(dict(model=m,N=N,lnZ=Z[i],weight=np.exp(Z[i]-logsumexp(Z)),best_lnL=f[i]['ll']))
        h=cur['hd14']
        print(f"{m:20} {h['logZ']:10.5f} {h['se']:.6f} {h['ESS']:9.1f} {best[m]['ll']:9.4f}")
    for e in evid:
        if e['model']=='bh': e['delta_pl']=e['lnZ']-stats['pl'][e['variant']]['logZ']
    write('summary.json',stats);write('posterior.json',post);write('fits.json',best)
    np.savez_compressed(R/'samples.npz',**samples)
    rows('evidence.csv',evid);rows('rank.csv',ranks)
    rows('lattice.csv',[dict(N=int(N),L=l,sigma=s,t=t,beta_H=b) for N,l,s,t,b in LAT])
if __name__=='__main__': main()
