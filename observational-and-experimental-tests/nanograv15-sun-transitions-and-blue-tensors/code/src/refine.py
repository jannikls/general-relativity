"""Importance integration of sparsely occupied regions, independent scrambled nets."""
from infer import *
REFINE=['hard','md','relax_sw_dr','relax_env_dr','relax_mix_dr']
def integrate(job):
    name,cap,rep=job
    seed=721901+rep*100+REFINE.index(name)+(cap<.3)*10
    k=18
    b=region(name)
    dim=len(b)
    dr=name.startswith('relax')
    a=qmc.Sobol(dim+dr,scramble=True,seed=seed).random_base2(k)
    x=b[:,0]+a[:,:dim]*np.diff(b,axis=1).T
    rank=(a[:,-1]*len(LAT)).astype(int) if dr else np.full(len(a),2)
    jac=np.ones(len(x))
    def bend(i,e):
        x[:,i]=b[i,0]+(b[i,1]-b[i,0])*a[:,i]**e
        jac[:]*=e*a[:,i]**(e-1)
    if dr:
        bend(0,1.5); bend(2,3); bend(3,3)
        if dim==5: bend(4,2)
        N,l=LAT[rank,:2].T
        ad=30*l/(4*np.pi**2*2*(N*N-1)*x[:,2]**4)
        gr,gs=degrees(10**x[:,0])
        maxq=np.minimum(0.,np.log10(cap/((1+ad)*gr/1.75*(10.75/gs)**(4/3))))
        assert np.all(maxq>-3)
        x[:,1]=maxq-(3+maxq)*a[:,1]**3
        jac*=a[:,1]**2*(3+maxq)
    else:
        bend(2,2)
        # 15% original log r prior + 85% focused about y_2. Invert the mixture CDF.
        fr=horizon(10**x[:,2])
        y=tensor(x[:,1],fr,fr*np.exp(5 if name=='md' else 0),F[1:2])[:,0]
        lo,hi=b[0]
        l=np.clip(-10.6-np.log10(np.maximum(y,1e-100)),lo,hi)
        h=np.clip(l+2.1,lo,hi)
        focus=(h-l>1.e-6)&(y>0)
        l=np.where(focus,l,lo); h=np.where(focus,h,hi)
        left=.15*(l-lo)/(hi-lo)
        right=.85+.15*(h-lo)/(hi-lo)
        u=a[:,0]
        x[:,0]=np.where(u<left,lo+u*(hi-lo)/.15,
                 np.where(u>right,hi-(1-u)*(hi-lo)/.15,l+(u-left)*(h-l)/(right-left)))
        jac*=np.where((u<left)|(u>right),1/.15,(h-l)/((hi-lo)*(right-left)))
    rows=[]
    for i in range(0,len(x),4096):
        sl=slice(i,i+4096)
        y,u=evalmodel(name,x[sl],F,rank[sl])
        ok=u['valid']&(u['dneff']<cap)
        L=ll(y[:,:14])
        cols=dict(hd14=L,perturbative=np.where(u.get('Pmax',0)<1,L,-np.inf),
                  hd30=ll(y),cp14=ll(y[:,:14],'cp'),floor=ll(y[:,:14],eps=1.e-4),
                  hd5=ll(y[:,:5]),hd7=ll(y[:,:7]))
        if not dr:
            cols['all14']=np.where(u['edge']>=F[13],L,-np.inf)
            cols['P01']=np.where(u['Pmax']<.1,L,-np.inf)
        rows.append(np.where(ok,np.stack(list(cols.values())),-np.inf))
    out={}
    rng=np.random.default_rng(seed)
    for tag,L in zip(cols,np.concatenate(rows,axis=1)):
        z=L+np.log(jac)
        norm=logsumexp(z)
        w=np.exp(z-norm)
        item=dict(logz=norm-k*np.log(2),ess=1/(w@w))
        if tag=='hd14' or (not dr and tag=='perturbative'):
            j=rng.choice(len(w),size=1024,replace=True,p=w)
            item['samples']=np.column_stack([x[j],rank[j],L[j]]).tolist()
            j=L.argmax()
            item.update(x=x[j].tolist(),rank=int(rank[j]),max=float(L[j]))
            if dr: item['rankZ']=[logsumexp(z[rank==i])+np.log(len(LAT)/len(x)) for i in range(len(LAT))]
        out[tag]=item
    return dict(name=name,cap=cap,rep=rep,k=k,seed=seed,metrics=out)
if __name__=='__main__':
    jobs=[(m,c,i) for m in REFINE for c in (.30,.226) for i in range(12)]
    with ProcessPoolExecutor(1) as pool,open('out/refine.jsonl','w') as fp:
        for i,obj in enumerate(pool.map(integrate,jobs)):
            fp.write(json.dumps(obj,separators=(',',':'),allow_nan=False)+'\n')
            if i%6==0: print(i,obj['name'],obj['cap'],obj['metrics']['hd14']['logz'],obj['metrics']['hd14']['ess'])
    print('done',len(jobs))
