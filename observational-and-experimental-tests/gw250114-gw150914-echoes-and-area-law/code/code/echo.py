from common import *
import sys
from scipy.stats import binomtest
D=np.arange(int(.18*F),int(np.ceil(.42*F))+1)
G=np.array([-.5,0.,.5])
A=np.array([0.,.05,.1,.2,.5])
LO,HI=-196,111
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def lock():
    return {p:sha(p) for p in ['code/common.py','code/echo.py','PLAN.md']}
def prepare(z):
    x=pe(z.e)
    param=[np.median(x[k]) for k in ['mass_1','mass_2','spin_1z','spin_2z']]
    y,o=imr(*param)
    h=[]; report={'parameters':param,'primary_fit':[]}
    for d in range(2):
        fir=z.fir(d); r=len(fir)//2
        a,b=-532,25
        w=signal.convolve(z.x[d,z.origin[d]+a-r:z.origin[d]+b+r],fir,'valid')
        model=np.array([signal.convolve(v[o+a-r:o+b+r],fir,'valid') for v in y])
        coeff=np.linalg.lstsq(model.T,w,rcond=None)[0]
        report['primary_fit'].append(dict(coeff=coeff,norm=np.linalg.norm(coeff@model)))
        h.append(np.array([coeff,[-coeff[1],coeff[0]]])@y[:,o+LO:o+HI]*signal.windows.tukey(HI-LO,.28))
    raw=np.array(h)
    w=np.array([[np.convolve(v,z.fir(d)) for v in raw[d]] for d in range(2)])
    gram=sum(v@v.T for v in w)
    eig,U=np.linalg.eigh(gram)
    report['unit_norm']=np.sqrt(gram[0,0]); report['singular']=np.sqrt(eig)
    # retain physical waveform amplitudes in injections
    Q=(U@np.diag(eig**-.5)@U.T)@w
    assert np.max(abs(sum(v@v.T for v in Q)-np.eye(2)))<1e-10
    assert D.min()>w.shape[-1]
    assert D.min()+LO-2*r>b+r and 2*D.max()+HI+2*r<F
    return raw,Q,report
def score(data,Q,firs,save=False):
    # Rows are raw detector segments, peak aligned in each detector.
    # Return two-dimensional real matched-filter projections.
    zs=[]
    for d,fir in enumerate(firs):
        yy=signal.fftconvolve(data[d],fir[None,:],axes=-1,mode='same')
        r=len(fir)//2
        zs.append(np.stack([signal.fftconvolve(yy,h[None,::-1],axes=-1,mode='valid') for h in Q[d]],axis=-1))
    j=D+LO-r; k=2*D+LO-r
    def bank(s):
        return np.stack([(s[:,j]+g*s[:,k])/np.sqrt(1+g*g) for g in G],axis=1)
    def maximum(b):
        v=np.linalg.norm(b,axis=-1)
        ix=v.reshape(len(v),-1).argmax(1); ig,id_=np.divmod(ix,len(D))
        return np.c_[v[np.arange(len(v)),ig,id_],D[id_],G[ig]]
    proj=bank(zs[0]+zs[1])
    return maximum(proj),maximum(bank(zs[0]-zs[1])),proj if save else None
def segments(z,on=False):
    # first r output samples may be corrupted by padding, never used
    return np.stack([z.pieces(d,0,F,on) for d in range(2)])
def generate(z):
    raw,Q,rep=prepare(z)
    rng=np.random.default_rng(970142+EV.index(z.e))
    id_=rng.permutation(N*len(A))
    amps=A[id_//N]; idx=id_%N
    labels=np.c_[idx,amps,rng.choice(D,len(id_)),rng.choice(G,len(id_)),rng.uniform(0,2*np.pi,len(id_))]
    data=segments(z)
    path='blind_'+z.e
    xx=np.lib.format.open_memmap(path+'.npy','w+',dtype=float,shape=(len(id_),2,F))
    for k,(i,a,lag,g,phi) in enumerate(labels):
        xx[k]=data[:,int(i)]
        u=a*(np.array([np.cos(phi),np.sin(phi)])@raw)
        for t,c in [(int(lag),1),(2*int(lag),g)]:xx[k,:,t+LO:t+HI]+=c*u
    del xx
    np.save(path+'_labels.npy',labels)
    dump('results/'+path+'_commit.json',dict(code=lock(),batch=sha(path+'.npy'),labels=sha(path+'_labels.npy'),reference=rep))
def blind(z):
    path='blind_'+z.e
    meta=json.load(open('results/'+path+'_commit.json'))
    assert lock()==meta['code'] and sha(path+'.npy')==meta['batch']
    xx=np.load(path+'.npy',mmap_mode='r')
    _,Q,_=prepare(z)
    out=[]
    for j in range(0,len(xx),128):
        v,flip,_=score(xx[j:j+128].transpose(1,0,2),Q,[z.fir(d) for d in range(2)])
        out.extend(np.c_[v,flip[:,0]])
    file='results/'+path+'_scores.csv'
    rows(file,['max','lag_samples','second_ratio','L1_flip'],out)
    dump('results/'+path+'_scored.json',dict(scores=sha(file),code=lock()))
def decode(e):
    path='blind_'+e
    s='results/'+path+'_scores.csv'
    assert sha(s)==json.load(open('results/'+path+'_scored.json'))['scores']
    assert sha(path+'_labels.npy')==json.load(open('results/'+path+'_commit.json'))['labels']
    label=np.load(path+'_labels.npy'); out=np.loadtxt(s,delimiter=',',skiprows=1)
    rows('results/'+path+'_key.csv',['trial','A','lag_samples','second_ratio','phase_rad'],label)
    neg=out[label[:,1]==0,0]
    assert len(neg)==N
    threshold=np.sort(neg)[int(np.ceil(.99*(N+1)))-1]
    result=dict(threshold=threshold,by_amplitude={})
    for a in A:
        ok=label[:,1]==a; b=out[ok]
        assert ok.sum()==N
        detect=b[:,0]>threshold
        success=detect & (np.abs(b[:,1]-label[ok,2])<=8)
        n=int(detect.sum())
        result['by_amplitude'][str(a)]=dict(n=n,fraction=n/N,within_8_samples=int(success.sum()),
              binomial95=list(binomtest(n,N).proportion_ci()),median=np.median(b[:,0]))
    dump('results/'+path+'_recovery.json',result)
    print(e,result)
def unblind(z):
    e=z.e; path='results/blind_'+e
    assert lock()==json.load(open(path+'_scored.json'))['code'] and Path(path+'_recovery.json').exists()
    raw,Q,rep=prepare(z)
    data=segments(z,True)
    arr=[score(data[:,i:i+128],Q,[z.fir(d) for d in range(2)],True) for i in range(0,N+1,128)]
    v,flip,proj=[np.concatenate(col) for col in zip(*arr)]
    key=np.loadtxt(path+'_key.csv',delimiter=',',skiprows=1)
    check=np.loadtxt(path+'_scores.csv',delimiter=',',skiprows=1)
    mask=key[:,1]==0
    assert np.allclose(v[key[mask,0].astype(int)],check[mask,:3],atol=1.e-9,rtol=0.)
    norms=np.linalg.norm(proj,axis=-1)
    # Neyman inversion via per-template error balls. Take the union over unknown true index.
    k=int(np.ceil(.90*(N+1)))
    err=np.partition(norms[:-1],k-1,axis=0)[k-1]
    den=np.sqrt(1+G[:,None]**2)*min(rep['singular'])
    upper=(norms[-1]+err)/den
    rep.update(main=rank(v[-1,0],v[:-1,0]),flip=rank(flip[-1,0],flip[:-1,0]),lag=v[-1,1]/F,
               ratio=v[-1,2],upper90=upper.max(),order=k,bank_lags=len(D),lag_range=[D[0]/F,D[-1]/F],
               subset_p=[rank(v[-1,0],v[:-1,0][idx])['p'] for idx in np.array_split(np.argsort(z.bg),4)])
    # Full template autocorrelation consistency, raw insertion in a zero vector
    zero=np.zeros((2,1,F)); d0=1200
    for j,c in [(d0,1),(2*d0,-.5)]:zero[:,0,j+LO:j+HI]=c*raw[:,0]
    ref=score(zero,Q,[z.fir(d) for d in range(2)])[0][0]
    assert abs(ref[0]-rep['unit_norm']*np.sqrt(1.25))<1e-8 and tuple(ref[1:])==(d0,-.5)
    rep['noiseless_check']=ref
    dump('results/'+e+'_echo.json',rep)
    rows('results/'+e+'_echo_trials.csv',['trial','score','lag_samples','ratio','flip_score'],
         ([i,*v[i],flip[i,0]] for i in range(N+1)))
    rows('results/'+e+'_delay_scan.csv',['sample','second_ratio','observed','error90','upper90'],
         ([j,g,norms[-1,l,i],err[l,i],upper[l,i]] for l,g in enumerate(G) for i,j in enumerate(D)))
    return v[:,0]
if __name__=='__main__':
    fft.set_workers(8)
    mode=sys.argv[1]
    with fft.set_workers(8):
        if mode=='open':
            v=np.maximum(*[unblind(Data(e)) for e in EV[:2]])
            dump('results/echo_family.json',rank(v[-1],v[:-1]))
        else:
            for e in EV[:2]:
                if mode=='decode':decode(e)
                else:{'generate':generate,'blind':blind}[mode](Data(e))
