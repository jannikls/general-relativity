from stationary import *
def survey(name,run):
    if run not in ('grid','repeat','analytic','allm'): raise ValueError(run)
    base=[0,.263,.5,.68,.7,.835,.836,.84,.845,.85,.853,.854,.86,.95,.99]
    roots=[.2629,.2631,.8353,.8355,.8531,.8533,.8538,.8541,.328,.3283,.8688,.8691,.3502,.3506,.87,.8704]
    if run=='grid':spins=sorted(set(base+roots+[round(.025*i,5) for i in range(40)]))
    elif run=='repeat':spins=sorted(set(roots+[0,.5,.68,.835,.853,.854,.95,.99]))
    elif run=='analytic':spins=[.68,.853,.95,.99]
    else:spins=base
    rows=[]
    for a in spins:
        t=time.time();hi=run=='repeat'
        tilt=.96 if hi else .87
        n=(38 if hi else 32)+(2 if a>.92 else 0)
        k=(9 if a<.35 else 11 if a<.7 else 13 if a<.9 else 15)+(2 if hi else 0)
        bg=Stationary(a,n,k,tilt)
        out=dict(spin=a,basis=[n,k],tilt=tilt,residual=bg.error,spread=bg.spread,dM=bg.dM,dJ=bg.dJ,modes=[])
        if run=='allm': modes=[(l,m) for l in [2,3,4] for m in range(-l,l)]
        elif a in base or a in [.5,.99]: modes=[(l,l) for l in (2,3,4)]
        elif a in roots[8:12]:modes=[(3,3)]
        elif a in roots[12:]:modes=[(4,4)]
        else:modes=[(2,2)]
        for l,m in modes:
            nr=(204 if hi else 168)+(56 if a>.94 else 0)
            nx=(44 if hi else 36)+(6 if a>.94 else 0)
            if m<l and a>.9:nr+=70 if a<.98 else 230
            stencil=run in ['grid','repeat']
            y=solve(a,l,m,bg,nr,nx,tilt,stencil)
            if y['cal']>(1.e-6 if stencil else 1.e-7):y=solve(a,l,m,bg,min(650,nr*2),nx,tilt,stencil)
            out['modes'].append(y)
        rows.append(out)
        out['rss_KiB']=resource.getrusage(0).ru_maxrss
        print(a,round(time.time()-t,1),out['rss_KiB'],max(bg.error),max(q['cal'] for q in out['modes']),out['modes'][0]['half'][0],flush=True)
        with open(name+'.json','w') as f:json.dump(rows,f,default=serial,allow_nan=False)
if __name__=='__main__':survey(sys.argv[1],sys.argv[1])
