"""Exact segment formulas, diagnostic marginal boxes, and a queryable (r,n,T) window."""
from model import *
from pathlib import Path
import json,csv,argparse
R=Path('results')
PROBS=np.array([.025,.05,.16,.5,.84,.95,.975])
def quantiles(logpdf):
    # Integrate exp(piecewise linear log-density) in log10 rho, invert per cell.
    dx=5/9999
    d=np.diff(logpdf)
    mass=np.exp(logpdf[:-1])*dx*exprel(d)
    c=np.r_[0,np.cumsum(mass)]
    p=PROBS*c[-1]
    j=np.searchsorted(c,p)-1
    u=(p-c[j])/(dx*np.exp(logpdf[j]))
    z=d[j]
    return -9+dx*(j+np.where(z==0,u,np.log1p(u*z)/np.where(z==0,1,z)))
Q=10**(LOGC[:,None]+2*np.stack([quantiles(row) for row in HD]))
def integral_many(n,fr):
    # Union of requested endpoints and all table knots. One cumulative integral per n.
    x=np.unique(np.r_[IR,FF[(FF>IR)&(FF<max(fr))],fr])
    l=np.log(x);p=np.log(trans(x))+n*(l-np.log(F0))
    c=np.r_[0,np.cumsum(np.exp(p[:-1])*np.diff(l)*exprel(np.diff(p)))]
    return AS*c[np.searchsorted(x,fr)]
def bands(n,T,md=False,cap=.3):
    T=np.atleast_1d(T)
    m=np.full(len(T),float(n))
    fr,e,_,J,U,P=cutoff(m,T,md)
    I=integral_many(n,fr)
    if md: I+=AS*trans(fr)*(fr/F0)**n*5*exprel(5*(n-2))
    K=tensor(m,fr,e,F[:14])
    def divide(a,b): return np.divide(a,b,out=np.full_like(b,np.inf),where=b>0)
    upper=np.minimum(np.minimum(RMAX,UNIT*cap/I),divide(U,J))
    result=dict(fr=fr,edge=e,I=I,J=J,LVK=U,P=P,upper=upper,
                f2lo=np.maximum(1e-24,divide(1e-10,K[:,1])))
    result['upper_P1']=np.minimum(upper,1/P)
    for count in (3,14):
        s='box'+str(count)
        a=K[:,:count]
        lo=divide(Q[:count,0],a).max(1)
        hi=divide(Q[:count,-1],a).min(1)
        result[s+'lo']=np.maximum(1e-24,lo)
        result[s+'hi']=np.minimum(upper,hi)
        result[s+'hi_P1']=np.minimum(result[s+'hi'],1/P)
    return result
def query(n,T,md=False,cap=.3):
    if not (0<=n<=4 and .005<=T<=1.e9 and 0<cap<=.3): raise ValueError('outside declared domain')
    b={k:float(v[0]) for k,v in bands(n,T,md,cap).items()}
    a=dict(model='md' if md else 'hard',n=n,T_GeV=T,cap=cap)
    a.update({k:b[k] for k in ['fr','edge','I','J','LVK','P']})
    def window(lo,hi): return [lo,hi] if lo<hi else None
    for p in ['', '_P1']:
        a['external'+p]=window(1e-24,b['upper'+p])
        a['f2'+p]=window(b['f2lo'],b['upper'+p])
        for x in ('box3','box14'): a[x+p]=window(b[x+'lo'],b[x+'hi'+p])
    return a
def hard_tilt():
    # Project log r out of all bin inequalities by pairwise elimination.
    a=np.log(Q[:14,0]/(AS*trans(F[:14])))
    b=np.log(Q[:14,-1]/(AS*trans(F[:14])))
    c=np.log(F[:14]/F0)
    a,b,c=np.r_[a,np.log(1e-24)],np.r_[b,np.log(RMAX)],np.r_[c,0.]
    lo,hi=0,4
    for i in range(len(a)):
        for j in range(len(b)):
            # a[i] - n c[i] < b[j] - n c[j]
            if c[i]>c[j]: lo=max(lo,(a[i]-b[j])/(c[i]-c[j]))
            if c[i]<c[j]: hi=min(hi,(a[i]-b[j])/(c[i]-c[j]))
    return lo,hi
def make():
    records=[]
    for i in range(len(F)):
        v=dict(bin=i+1,f_Hz=F[i],C=10**LOGC[i],transfer=trans(F[i]),grid_min=10**(LOGC[i]-18))
        v.update({'q'+str(int(p*1000)).zfill(3):q for p,q in zip(PROBS,Q[i])})
        records.append(v)
    with (R/'frequencies.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n');w.writeheader();w.writerows(records)
    N=np.linspace(0,4,201)
    T=np.unique(np.r_[np.geomspace(.005,1.e9,241),np.geomspace(.01,100,321),1.2,.7,.65])
    for m in ['hard','md']:
        vals=[bands(n,T,m=='md') for n in N]
        np.savez_compressed(R/('window_'+m+'.npz'),n=N,T=T,**{k:np.stack([v[k] for v in vals]) for k in vals[0]})
    examples=[query(n,t,md) for n,t,md in [(2.25,1.2,False),(1.1,.7,True),(2.2,.65,True),(2,1.e9,False),(2,1.e7,True)]]
    for j,(r,count) in enumerate([(1.35e-12,14),(.0011,3),(3.3e-12,14)]):
        p=examples[j];l,h=p['box'+str(count)]
        assert l<=r<h
        y,u=evalmodel(p['model'],np.array([[np.log10(r),p['n'],np.log10(p['T_GeV'])]]),exact=True)
        p.update(witness_r=r,lnL=ll(y)[0],DeltaN=u['dneff'][0],Pmax=u['Pmax'][0])
    out=dict(examples=examples,hard_all14_tilt_before_budget=hard_tilt(),
             temperature_f14_GeV=brentq(lambda x:horizon(x)-F[13],.005,10),
             temperature_f2_GeV=brentq(lambda x:horizon(x)-F[1],.005,10))
    (R/'window.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--at',nargs=2,type=float,metavar=('TILT','GEV'));p.add_argument('--md',action='store_true')
    p.add_argument('--cap',type=float,default=.3)
    a=p.parse_args()
    if a.at: print(json.dumps(query(*a.at,a.md,a.cap),indent=2,allow_nan=False))
    else: make()
