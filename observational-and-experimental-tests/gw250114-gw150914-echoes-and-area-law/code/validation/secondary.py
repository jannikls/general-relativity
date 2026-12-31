"""GLS and real-noise refits, geometric detector inversion, direct area products."""
from independent import *
import tarfile
from scipy.interpolate import make_interp_spline
def area(m,a):
    # Horizon area = 4 pi(r_+^2 + a_Kerr^2)
    return 4*np.pi*((m+np.sqrt(m*m-(m*a)**2))**2+(m*a)**2)
def split_area():
    compare=obj('GW250114_split_areas')
    with tarfile.open('raw/lvk.tar.gz') as t:
        def file(path):
            return io.BytesIO(t.extractfile('data/'+path).read())
        with h5py.File(file('area_law_inspiral_data.hdf5')) as h:
            idx=list(h['times'][()]).index(-40)
            initial=h['area_insp_'+str(idx)][()]
        for key in ['220_10.5M','220+221_6M','pyRing']:
            if key=='pyRing':
                final=np.load(file('remnant_area_pyring_reweighted.npy'),allow_pickle=False)
            else:
                with h5py.File(file(f'ringdown_areas/{key}_final_mass_spin_area.hdf5')) as h:
                    final=h['Area_f'][()]
                    diff=abs(final/area(h['M_f'][()],h['chi_f'][()])-1)
                    print(key,'max Kerr area relative residual',diff.max())
                    assert diff.max()<1e-6
            ratios=np.divide.outer(final,initial)
            n=int((ratios<=1).sum())
            p=np.quantile(ratios,[.05,.5,.95],method='inverted_cdf',overwrite_input=True)
            print(key,'non-increasing, pairs, quantiles',n,ratios.size,p)
            assert compare[key]['nonincreasing']==n and compare[key]['pairs']==ratios.size
            valid(p,compare[key]['ratio'],1e-11)
            del ratios
def imr(z):
    x=z.pe
    init=sum(area(x['mass_'+j],x['a_'+j]) for j in ('1','2'))
    r=area(x['final_mass'],x['final_spin'])/init
    p=np.quantile(r,[.05,.5,.95])
    print(z.name,'IMR n, non-increasing, ratio quantiles',len(x),sum(r<=1),p)
    valid(p,obj('catalog')[z.name]['IMR_area_ratio'],1e-11)
    assert sum(r<=1)==0
    return np.median(init)
def whiter(p):
    # Explicit cosine transform at finite lags and triangular elimination.
    f=np.arange(p.size)*.25
    spec=p.clip(min=.1*np.median(p[800:1401]))*(2-2*np.cos(2*np.pi*f/FS))**2
    c=fft.dct(spec,type=1)[:254]/8
    cov=c[np.abs(np.subtract.outer(np.arange(254),np.arange(254)))]
    root=np.linalg.cholesky(cov)
    precision=linalg.solve_triangular(root,np.eye(254),lower=True)
    B=np.eye(254,256)-2*np.eye(254,256,1)+np.eye(254,256,2)
    W=precision@B
    print('cov conditioning, forbidden weights, whitening residual',np.linalg.cond(cov),np.count_nonzero(np.triu(W,3)),abs(precision@cov@precision.T-np.eye(254)).max())
    assert not np.triu(W,3).any()
    return W
def freq(m,a):
    vec=lal.CreateCOMPLEX16Vector(2)
    lalsimulation.SimIMREOBGenerateQNMFreqV2fromFinal(vec,float(m),float(a),2,2,2)
    return vec.data.copy()
def design(q):
    y=np.exp(1j*q[...,None]*np.arange(256)/FS)
    return np.concatenate([y.real,y.imag],axis=-2)[...,[0,2,1,3],:].swapaxes(-2,-1)
def bases(model):
    # Orthonormalize via the 4x4 normal matrix. First two columns span 220.
    L=np.linalg.cholesky(model.swapaxes(-2,-1)@model)
    return np.linalg.inv(L)@model.swapaxes(-2,-1)
def project(grid,obs):
    X=sum(np.square(A.reshape(-1,254)@y) for A,y in zip(grid,obs))
    result=X.reshape(-1,4,obs[0].shape[1]).cumsum(1)
    return result[:,[1,3]]
def ring(z,ai):
    x=z.pe
    m=np.median(x['final_mass'])
    a=np.median(x['final_spin'])
    q=freq(m,a)
    print('reference mass/spin',m,a,'Hz ms',q.real/(2*np.pi),1000/q.imag)
    W=list(map(whiter,z.ps))
    fmodel=[w@design(q) for w in W]
    # Generate the LAL frequencies separately for all grid points.
    params=np.array([(k/2,j/100) for j in range(96) for k in range(80,201)])
    freqs=np.stack([freq(*p) for p in params])
    grids=design(freqs)
    U=[bases(w@grids) for w in W]
    starts=[4,6,8,10.5,12,16,20]
    trial=tab(z.name+'_ring_trials')[:,1:]
    gr=tab(z.name+'_ring_grid')
    fit=tab(z.name+'_ring_refits')
    gains=[]
    for h in starts:
        start=round(h*m*lal.MTSUN_SI*FS)
        obs=[w@z.cut(d,start,start+256).T for d,w in enumerate(W)]
        powers=[]
        for n in (2,4):
            # Compute gain directly by residual sum of squares in the finite cut.
            coeff=[linalg.lstsq(A[:,:n],b)[0] for A,b in zip(fmodel,obs)]
            if h==10.5 and n==2: ringco=np.stack([c[0]-1j*c[1] for c in coeff])
            powers.append(sum((b*b-(b-A[:,:n]@c)**2).sum(axis=0) for c,A,b in zip(coeff,fmodel,obs)))
        base,two=powers
        inc=two-base
        gains.append(inc)
        j=2*starts.index(h)
        err=abs(np.column_stack([base,inc])-trial[:,j:j+2]).max()
        valid(np.column_stack([base,inc]),trial[:,j:j+2],2e-4)
        free=project(U,[y[:,-1:] for y in obs])[:,:,0]
        i,k=free.argmax(axis=0)
        diff=free[k,1]-free[i,0]
        print('M, sample, 220/rank, gain/rank, max table error, best M/spins, free gain',h,start,base[-1],rank(base),inc[-1],rank(inc),err,params[i],params[k],diff)
        for loc,label in [(i,'220'),(k,'220+221')]:
            point=obj(z.name+'_ring')['fits'][str(h)][label]
            valid(params[loc],[point['best_mass'],point['best_spin']],1e-12)
            valid(area(*params[loc])/ai,point['area_over_IMR_initial_median'],1e-11)
        if h not in [6,10.5]: continue
        print('220 and 220+221 point area ratios',area(*params[i])/ai,area(*params[k])/ai)
        target=gr[gr[:,0]==h,1:]
        valid(np.column_stack([params,free]),target,2e-4)
        injected=[]
        for A,y in zip(U,obs):
            B=A[i,:2]
            injected.append(y[:,:-1]+B.T@(B@y[:,-1:]))
        values=[]
        for l in range(0,1024,64):
            res=project(U,[v[:,l:l+64] for v in injected])
            mx=res.max(0)
            values.append(np.column_stack([params[res[:,0].argmax(0)],mx[1]-mx[0]]))
        refits=np.vstack(values)
        target=fit[fit[:,0]==h][:,[2,3,5]]
        valid(refits,target,2e-4)
        boundary=((refits[:,0]==40)|(refits[:,0]==100)|(refits[:,1]==0)|(refits[:,1]==.95))
        print('refit gain rank, boundaries, max |gain error|',rank(np.append(refits[:,-1],diff)),boundary.sum(),abs(refits-target).max())
    return np.max(gains,axis=0),ringco,q[0]
def antenna(x):
    detectors=[lal.CachedDetectors[d] for d in (lal.LHO_4K_DETECTOR,lal.LLO_4K_DETECTOR)]
    gmst=np.array([lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(t)) for t in x['geocent_time']])
    phi=x['ra']-gmst
    c,s=np.cos(phi),np.sin(phi)
    u,v=np.cos(x['dec']),np.sin(x['dec'])
    r=np.column_stack([u*c,u*s,v])
    t=np.column_stack([s,-c,np.zeros(len(v))])
    b=np.column_stack([-v*c,-v*s,u])
    rows=[]
    for site in detectors:
        D=np.asarray(site.response,dtype=float)
        row=np.column_stack([((t@D)*t-(b@D)*b).sum(1),2*((t@D)*b).sum(1)])
        rows.append(row)
    delay=r@(detectors[1].location-detectors[0].location)/lal.C_SI
    return np.stack(rows,axis=1),delay
def primary(z,error,idx):
    # Evaluate a cubic B-spline, use 2x2 normal equations, interpolate coefficients.
    co=[]
    for d,w in enumerate(z.filter):
        Y=signal.oaconvolve(z.cut(d,-697,190),w[None,:],mode='valid',axes=1)
        shifts=np.arange(-192,193)/32
        spl=make_interp_spline(np.arange(z.wave.size),z.wave,k=3)
        basis=spl(z.peak+np.arange(-697,190)+shifts[:,None])
        filtered=signal.oaconvolve(basis,w[None,:],mode='valid',axes=1)
        model=np.stack([filtered.real,filtered.imag],1)
        P=np.linalg.inv(model@model.transpose(0,2,1))@model
        vals=(P[:,0]-1j*P[:,1])@Y.T
        x=(FS*error if d else np.zeros(len(idx)))*32+192
        left=x.astype(int)
        assert np.all((0<=left)&(left<384))
        def evaluate(j):
            return vals[left,j]*(left+1-x)+vals[left+1,j]*(x-left)
        co.append([vals[192,-1],evaluate(-1),evaluate(idx)])
    return co
def polar(z,ringco,q):
    R,tau=antenna(z.pe)
    dt=tau-z.lag
    n=len(dt)
    ref=obj(z.name+'_parity')
    cond=np.linalg.cond(R)
    det=np.linalg.det(R)
    print('delays ms, cond, cond_max, det+ count',np.quantile(1e3*tau,[.05,.5,.95]),np.quantile(cond,[.05,.5,.95]),cond.max(),sum(det>0))
    valid(np.quantile(1e3*tau,[.05,.5,.95]),ref['delay_ms'])
    valid(np.quantile(cond,[.05,.5,.95]),ref['condition'])
    idx=np.random.default_rng(6681+z.i).integers(0,1024,n)
    pr=primary(z,dt,idx)
    rd=[[c[-1],c[-1]*f,c[idx]*f] for c,f in zip(ringco,[np.ones(n),np.exp(-1j*q*dt)])]
    a,b=R[:,0].T
    c,d=R[:,1].T
    def stokes(h,l):
        # Cramer's rule, cancelling the common real determinant squared.
        p=d*h-b*l
        x=a*l-c*h
        return 2*(np.conj(p)*x).imag/(abs(p)**2+abs(x)**2)
    for sign in (-1,1):
        valid(stokes(a+1j*sign*b,c+1j*sign*d),sign,1e-8)
    for k,((h0,h,dh),(l0,l,dl)) in [('primary',pr),('ring220',rd)]:
        v=stokes(h,l)
        noisy=stokes(h+dh,l+dl)
        phase=np.angle(-l0/h0)
        print(k,'offset, sky quantiles, positive, perturbed+, cond<=10 positive / total',phase,np.quantile(v,[.05,.5,.95]),sum(v>0),sum(noisy>0),sum((v>0)&(cond<=10)),sum(cond<=10))
        valid(stokes(h.conjugate(),l.conjugate()),-v)
        assert (v*stokes(h,-l)<=0).all() and v.min()<0<v.max()
        valid(phase,ref[k]['offset_from_pi_rad'],2e-6)
        for label,values in [('sky',v),('plus_noise',noisy),('fixed_delay',stokes(h0,l0)),('L1_flip',stokes(h,-l))]:
            assert sum(values>0)==ref[k][label]['positive_count']
            valid(np.quantile(values,[.05,.5,.95]),ref[k][label]['V_I'],2e-6)
if __name__=='__main__':
    verify_inputs()
    split_area()
    gains=[]
    for i in range(2):
        z=Experiment(i)
        ai=imr(z)
        g,c,q=ring(z,ai)
        gains.append(g)
        polar(z,c,q)
        del z
    j=np.max(gains,axis=0)
    print('maximum fixed-gain family, rank',j[-1],rank(j))
