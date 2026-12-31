from model import *
from scipy.stats import qmc
from scipy.special import logsumexp
from scipy.optimize import differential_evolution
from concurrent.futures import ProcessPoolExecutor
import json,sys,resource,time
MODELS=['bh','pl','shape_sw','shape_env','hard','md',
        'thin_sw_dr','thin_env_dr','thin_mix_dr','thin_mix_vis','thin_mix_dr_plus',
        'relax_sw_dr','relax_env_dr','relax_mix_dr','relax_sw_vis','relax_env_vis','relax_mix_vis','relax_mix_dr_plus']
HOSTS=['first','second','third']
def region(p):
    return np.array([a[1:] for a in bounds(p)])
def sample(job):
    name,rep=job
    seed=924100+rep*100+MODELS.index(name)
    rng=np.random.default_rng(seed)
    ranks='thin' in name or 'relax' in name
    b=region(name)
    k=18 if not name.startswith('thin') else 15
    A=qmc.Sobol(len(b)+int(ranks),scramble=True,seed=seed).random_base2(k)
    x=b[:,0]+A[:,:len(b)]*np.diff(b,axis=1).T
    rank=(A[:,-1]*len(LAT)).astype(int) if ranks else np.full(len(x),2)
    L=[]
    for i in range(0,len(x),4096):
        sl=slice(i,i+4096)
        y,u=evalmodel(name,x[sl],F,rank[sl])
        a=y[:,:14]
        l=ll(a)
        ok=u['valid']&(u['dneff']<.30)
        st=u['valid']&(u['dneff']<.226)
        pt=ok&(u.get('Pmax',0.)<1.)
        L.append(np.array([np.where(ok,l,-np.inf),np.where(st,l,-np.inf),np.where(pt,l,-np.inf),
             np.where(ok,ll(y),-np.inf),np.where(ok,ll(a,'cp'),-np.inf),
             np.where(ok,ll(a,eps=1.e-4),-np.inf),np.where(ok,ll(a[:,:5]),-np.inf),
             np.where(u['valid'],l,-np.inf),np.where(ok,ll(a[:,:7]),-np.inf)]))
    L=np.concatenate(L,axis=1)
    out={}
    for tag,lls in zip(['hd14','strict','perturbative','hd30','cp14','floor','hd5','noBudget','hd7'],L):
        idx=lls.argmax()
        ln=logsumexp(lls)
        w=np.exp(lls-ln)
        out[tag]=dict(logz=ln-k*np.log(2),survive=np.isfinite(lls).mean(),ess=1/(w@w),max=lls[idx],x=x[idx].tolist(),rank=int(rank[idx]))
        if tag=='hd14':
            j=rng.choice(len(w),size=1024,replace=True,p=w)
            out['samples']=np.column_stack([x[j],rank[j],lls[j]]).tolist()
            out['rankZ']=[logsumexp(lls[rank==i])-np.log((rank==i).sum()) for i in range(len(LAT))] if ranks else []
    return dict(name=name,rep=rep,k=k,seed=seed,metrics=out)
def objective(x,name,rank,cap=.3):
    y,u=evalmodel(name,np.atleast_2d(x.T),rank=rank)
    return np.where(u['valid']&(u['dneff']<cap),-ll(y),1.e4+u['dneff'])
def fit(job):
    name,r=job
    b=region(name)
    res=differential_evolution(objective,b,args=(name,r),seed=759+r,popsize=22,
       updating='deferred',vectorized=True,tol=1.e-8,maxiter=240,polish=False)
    x=res.x
    y,u=evalmodel(name,x[None,:],rank=r,exact=True)
    return dict(name=name,rank=r,x=x.tolist(),ll=ll(y)[0],y=y[0].tolist(),bins=bins(y)[0].tolist(),
                checks={k:float(np.atleast_1d(v)[0]) for k,v in u.items()},nit=res.nit)
def main(host):
    hid=HOSTS.index(host)
    jobs=[(m,r) for m in MODELS for r in range(12) if (0 if r<8 else 1+r%2)==hid]
    opt=[(m,r) for m in MODELS for r in (range(len(LAT)) if 'thin' in m or 'relax' in m else [2])]
    opt=opt[hid::3]
    w=1
    print('host',host,'jobs',len(jobs),'fits',len(opt),'workers',w,flush=True)
    t=time.time()
    with ProcessPoolExecutor(w) as pool,open('out/'+host+'.jsonl','w') as fp:
        for i,obj in enumerate(pool.map(sample,jobs)):
            fp.write(json.dumps(obj,separators=(',',':'))+'\n')
            if i%4==0: print('qmc',i,obj['name'],obj['metrics']['hd14']['logz'],time.time()-t,flush=True)
        results=list(pool.map(fit,opt))
        json.dump(results,open('out/'+host+'_fit.json','w'))
    print('done',time.time()-t,'maxrss child',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
if __name__=='__main__': main(sys.argv[1])
