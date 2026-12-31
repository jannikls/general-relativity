"""Empirical mixture with exact decimal draw counts, separate bright H0 grid."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

import json, csv
from fractions import Fraction as F
import numpy as np
from catalog import write, cdf, out

probs=[.05,.1585,.50,.8415,.95]
cuts=[('Pantheon+',144),('DESY5',170),('Union3',192)]
tags={'wide':'dark_Xi0CDM_multipop_eps1','narrow':'dark_Xi0CDM_multipop_eps1_narrow',
      'spectral':'spectral_Xi0CDM_multipop','cm':'dark_cMCDM_multipop_eps1'}
def quant(v,w):
    i=np.argsort(v)
    # w are integer multiplicities proportional to 1/(2 N_pipeline)
    return v[i[np.searchsorted(10000*np.cumsum(w[i]),np.rint(np.array(probs)*10000).astype(int)*w.sum())]]
def calculate():
    summary=[]; masks=[]; draws=[]; inventory=[]
    for group,tag in tags.items():
        pools=[]; groupcounts=[]; cm=group=='cm'
        for pipeline in ['icarogw','gwcosmo']:
            f=f'data/c4_label_result_{pipeline}_PROD_{tag}.json'
            with open(f) as stream:
                j=json.load(stream,parse_float=str)
            p=j['posterior']['content']
            fields=['cM'] if cm else ['Xi0','n']
            priors={'H0':(65,77) if group=='narrow' else (10,120),'n':(.1,10),'Xi0':(.435,10),'cM':(-2.95,10)}
            for k in ['H0']+fields:
                b=j['priors'][k]
                assert b['__name__']=='Uniform' and tuple(float(b['kwargs'][t]) for t in ('minimum','maximum'))==priors[k]
            a=p[fields[0]]
            n=['0']*len(a) if cm else p['n']
            assert len(a)==len(n)
            draws.extend((group,pipeline,v,u) for v,u in zip(a,n))
            run=[F(v) if cm else 2*F(u)*(F(v)-1) for v,u in zip(a,n)]
            counts=[sum(abs(y)<=F(t,10000) for y in run) for _,t in cuts]
            groupcounts.append(counts)
            inventory.append([group,pipeline,len(a),*counts])
            pools.append(np.array([a,n,run],float))
        n1,n2=[v.shape[1] for v in pools]
        weights=np.repeat([n2,n1],[n1,n2])
        amp,n,run=np.hstack(pools)
        for i,(name,t) in enumerate(cuts):
            excluded=(F(groupcounts[0][i],n1)+F(groupcounts[1][i],n2))/2
            masks.append([group,name,t/1e4,str(excluded),float(excluded),float(1-excluded)])
            assert 0<excluded<F(1,20)
        values={'cM' if cm else 'Xi0':amp, 'abs_alpha0':np.abs(run)}
        if not cm: values['n']=n
        for z in [.01,.1,.5,1,1.5]:
            if cm:
                lam=1-.3065
                r=np.exp(-amp*np.log(.3065+lam/(1+z)**3)/(6*lam))
            else:
                r=1+(amp-1)*(-np.expm1(-n*np.log1p(z)))
            values['R'+str(z)]=r
        for key,v in values.items():
            qs=quant(v,weights)
            assert np.all(np.diff(qs)>0)
            if key.startswith('R'): assert qs[0]<.99+(.0099 if key=='R0.01' else 0) and qs[-1]>1.01
            summary.append([group,key,*qs])
    b=json.load(open('data/c4_label_result_GW170817_H0_posterior.json'))
    x,y=np.array(b['prior']),np.array(b['posterior'])
    assert len(x)==len(y)==1000 and (y>=0).all() and (np.diff(x)>0).all()
    with (out/'bright.txt').open('w') as stream:
        for xx,yy in zip(x,y):print(xx,yy,file=stream)
    summary.append(['GW170817','H0',*np.interp(probs,cdf(x,y),x)])
    write('sirens','group quantity q05 q1585 q50 q8415 q95',summary)
    write('fractions','group SN lower_bound incompatible_exact incompatible_fraction above_cut_fraction',masks)
    write('inventory','group pipeline N at_or_below_PantheonPlus DESY5 Union3',inventory)
    with (out/'draws.txt').open('w') as stream:
        for row in draws: print(*row,file=stream)
    print(len(draws),'posterior draws and',len(x),'bright-siren H0 grid points')
if __name__=='__main__': calculate()
