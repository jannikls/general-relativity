"""Post hoc falsification attempts. Keep original outcomes intact."""
from independent import *
def additional(z):
    h,k,smin=responses(z)
    windows=np.stack([z.cut(d,0,FS) for d in range(2)],axis=1)
    baseline,p=scores(windows[-1:],k)
    attack=windows[-1:].copy()
    attack[:,:,:211]+=3000
    attack[:,:,3883:]-=3000
    delta=np.max(abs(scores(attack,k)[1]-p))
    print('outside-support perturbation: max bank norm change',delta)
    assert delta<1e-7
    # Compare tests of coverage in held-out quarters. Inject independently
    # with a fresh seed into held-out data only. Refit no nuisance parameters.
    bank=np.concatenate([scores(c,k)[1] for c in np.split(windows[:-1],16)])
    sorted_time=np.argsort(z.time)
    rng=np.random.default_rng(20261231+z.i)
    for indices in np.split(sorted_time,4):
        train=np.setdiff1d(sorted_time,indices)
        radii=np.partition(bank[train],692,axis=0)[692]
        full=(p[0]+radii)/np.hypot(1,ratio[:,None])/smin
        # The same radii rule but now the three-quarter training set has n=768.
        ii=np.arange(len(indices))
        gi=rng.integers(3,size=len(indices))
        di=rng.integers(985,size=len(indices))
        ph=rng.uniform(-np.pi,np.pi,len(indices))
        noisecoverage=(bank[indices,gi,di]<=radii[gi,di]).sum()
        print('time span rel. event (s), rank, leave-out endpoint, random noise radii /256',
              z.time[indices[[0,-1]]]-[317,2822][z.i],1+sum(bank[indices].max((1,2))>=baseline[0,0]),full.max(),noisecoverage)
        for amp in [.1,.5,1.]:
            xb=windows[indices].copy()
            for j in ii:
                shape=amp*(np.cos(ph[j])*h[:,0]+np.sin(ph[j])*h[:,1])
                t=delay[di[j]]
                xb[j,:,t-196:t+111]+=shape
                xb[j,:,2*t-196:2*t+111]+=ratio[gi[j]]*shape
            injections=scores(xb,k)[1]
            bounds=(injections+radii)/np.hypot(1,ratio[None,:,None])/smin
            print('amplitude, coverage true cell, envelope /256',amp,(bounds[ii,gi,di]>=amp).sum(),(bounds.max((1,2))>=amp).sum())
    for lag in (737,1721):
        for g in ratio:
            for phase in (0.,.713):
                test=np.zeros((1,2,FS))
                shape=np.cos(phase)*h[:,0]+np.sin(phase)*h[:,1]
                for mult,weight in [(1,1),(2,g)]: test[0,:,mult*lag-196:mult*lag+111]+=shape*weight
                u=scores(test,k)[0][0]
                expected=np.hypot(1,g)*np.sqrt(sum((np.convolve(a,b)**2).sum() for a,b in zip(z.filter,shape)))
                valid(u[:3],[expected,lag,g],1e-8)
    print('12 edge injections recovered with expected phase-dependent norms')
    # Repeat post-hoc sign and timing controls.
    base=[]
    for shift,sign in [(0,1),(0,-1),(4,1),(8,1)]:
        xx=np.zeros((1,2,FS))
        for d in (0,1):
            for lag,g in [(1200,1),(2400,-.5)]:
                t=lag+d*shift
                xx[0,d,t-196:t+111]=g*h[d,0]*sign**d
        base.append(scores(xx,k)[0][0,0])
    print('retained after sign flip, +4, +8',np.array(base[1:])/base[0])
    # Do NOT use this to replace locked p. Pair both detectors at each lag.
    pos=np.argsort(z.time)
    peak=bank[pos].max(axis=(1,2))
    adjacent=np.diff(z.time[pos])==1
    print('adjacent n, correlation of consecutive maxima',sum(adjacent),np.corrcoef(peak[:-1][adjacent],peak[1:][adjacent])[0,1])
if __name__=='__main__':
    for i in [0,1]:
        additional(Experiment(i))
