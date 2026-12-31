"""Independent implementation. No target imports. Start from pin-checked HDF5.
Use compact tables solely as comparators after constructing the analysis inputs.
"""
from pathlib import Path
import numpy as np
from scipy import signal, fft, linalg, special
import csv, json, io, hashlib, sys, h5py
import lal, lalsimulation
if not __debug__: raise RuntimeError("Enable verification")
FS=4096
EVENTS=[
    ('GW250114',1420877824,1420878141,(.2190,.2165),'NR','bilby-NRSur7dq4_prod-reweighted'),
    ('GW150914',1126256640,1126259462,(.4230,.4161),'PE15','C01:Mixed')]
src=Path('.')
out=src/'results'
def tab(name,folder=out):
    return np.loadtxt(folder/(name+'.csv'),skiprows=1,delimiter=',')
def obj(name):
    return json.loads((out/(name+'.json')).read_text())
def valid(a,b,eps=1e-7,rtol=0.):
    np.testing.assert_allclose(a,b,atol=eps,rtol=rtol,equal_nan=False)
def rank(v):
    return int(np.sum(v>=v[-1]))
def verify_inputs():
    for row in csv.DictReader(open(src/'data/inputs.csv')):
        if row['path'].startswith('raw/'):
            f=Path(row['path'])
            with f.open('rb') as s:
                if hashlib.file_digest(s,'sha256').hexdigest()!=row['sha256']: raise ValueError(f)
            print('input verified',f)
def posterior(i):
    *_,alias,group=EVENTS[i]
    with h5py.File('raw/'+alias+'.h5') as h:
        return h[group]['posterior_samples'][()]
def strain(i,d,high):
    name,epoch,*_=EVENTS[i]
    root,hz=('16',16384) if high else ('raw',4096)
    p,=Path(root).glob(f'{d[0]}-*-{epoch}-4096.hdf5')
    with h5py.File(p) as h:
        meta=h['meta']
        assert meta['GPSstart'][()]==epoch and meta['Detector'][()].decode()==d and meta['Duration'][()]==4096
        series=h['strain/Strain']
        assert series.attrs['Xstart']==epoch and series.attrs['Xspacing']==1/hz and series.size==hz*4096
        good=np.ones(4096,dtype=bool)
        for group,key,bits in [('simple','DQ','DATA CBC_CAT1 CBC_CAT2 CBC_CAT3'),
                               ('injections','Inj','NO_CBC_HW_INJ NO_BURST_HW_INJ NO_DETCHAR_HW_INJ')]:
            data=h['quality'][group]
            names=list(data[key+'Shortnames'].asstr()[:])
            for flag in bits.split():
                good &= (data[key+'mask'][:] & (1<<names.index(flag)))!=0
        series=series[:]
    finite=np.isfinite(series.reshape(4096,hz)).all(axis=1)
    good &= finite
    print(name,d,hz,'finite seconds',finite.sum(),'accepted',good.sum())
    if high:
        # Process finite islands separately, no interpolation across gaps.
        reduced=np.full(FS*4096,np.nan)
        for sl in np.ma.clump_unmasked(np.ma.masked_invalid(series,copy=False)):
            a,b=sl.start,sl.stop
            if b-a<100: continue
            assert a%4==0 and b%4==0
            reduced[a//4:b//4]=signal.decimate(series[a:b],4,ftype='iir',zero_phase=True)
        series=reduced
        four,dq=strain(i,d,False)
        assert np.array_equal(dq,good)
        t=(EVENTS[i][2]-epoch)*FS
        filt=signal.butter(5,[40,550],btype='bandpass',fs=FS,output='sos')
        a,b=signal.sosfiltfilt(filt,np.array([series[t-4*FS:t+5*FS]*1e21,four[t-4*FS:t+5*FS]]))[:,FS:-FS]
        print('40-550 Hz seven-second correlation, relative residual',np.corrcoef(a,b)[0,1],np.linalg.norm(a-b)/np.linalg.norm(b))
    return series*1e21,good

def spectrum(x):
    # Compute individual periodograms directly, with analytic median correction.
    n=4*FS
    w=.5-.5*np.cos(2*np.pi*np.arange(n)/n)
    blocks=np.lib.stride_tricks.sliding_window_view(x,n)[::n//2]
    assert len(blocks)==63
    p=abs(np.fft.rfft(w*(blocks-blocks.mean(axis=1,keepdims=True))))**2
    p[:,1:-1]*=2
    bias=np.sum(1/np.arange(32,64))
    return np.maximum(1e-12,np.median(p,axis=0)/(np.dot(w,w)*FS*bias))
def kernel(p):
    f=np.arange(len(p))/4
    b=(1-np.cos(np.pi*np.clip((f-32)/18,0,1)))/2
    b*=.5+.5*np.cos(np.pi*np.clip((f-440)/120,0,1))
    w=b/np.sqrt((FS/2)*np.maximum(1e-32,p*16*np.sin(np.pi*f/FS)**4))
    center=np.fft.fftshift(np.fft.irfft(w))[8192-164:8192+165]
    return -np.diff(np.pad(center*signal.windows.tukey(329,.6),2),n=2)
class Experiment:
    def __init__(self,index,hi=False):
        self.i,self.hi=index,hi
        self.name,epoch,t,frac,*_=EVENTS[index]
        self.pe=posterior(index)
        data,quality=zip(*(strain(index,d,hi) for d in ('H1','L1')))
        self.x=data
        use=np.logical_and(*quality)
        dq=json.loads((src/'data'/(self.name+'_dq.json')).read_text())
        assert use.sum()==dq['coincident_seconds']
        use[np.abs(np.arange(4096)+epoch-t)<=12]=False
        start=np.flatnonzero(np.lib.stride_tricks.sliding_window_view(use,134).all(axis=1))[0]+3
        assert start+epoch==dq['psd_start'] and start+epoch+128==dq['psd_end']
        use[start-2:start+130]=False
        pool=np.array([k for k in range(1,len(use)-2) if use[k-1:k+3].all()])
        assert len(pool)==dq['eligible']
        picks=np.random.default_rng(59114+index).choice(pool,1024,replace=False)
        gps=tab(self.name+'_trials',src/'data')
        offsets=np.rint(FS*np.asarray(frac)).astype(int)
        valid(gps,np.column_stack([np.arange(1024),epoch+picks,np.tile(offsets,(1024,1))]),0)
        self.time=picks
        self.loc=np.add.outer(np.append(picks,t-epoch)*FS,offsets)
        self.lag=np.subtract(*offsets)/FS
        # Audit every actually accessible raw echo index and the full event exclusion.
        a=self.loc[:-1]+211
        b=self.loc[:-1]+3882
        assert ((b<start*FS)|(a>=(start+128)*FS)).all()
        assert ((b<(t-epoch-12)*FS)|(a>=(t-epoch+13)*FS)).all()
        assert (np.diff(np.sort(a,axis=0),axis=0)>3882-211).all()
        self.ps=np.stack([spectrum(y[start*FS:(start+128)*FS]) for y in data])
        ref=tab(self.name+'_psd',src/'data')[:,1:].T*1e42
        err=np.abs(self.ps/ref-1)
        print('quality, candidates, PSD GPS, nearest background s',dq['coincident_seconds'],len(pool),start+epoch,min(abs(picks+epoch-t)))
        print('PSD relative error all max, 40-550 median,max',err.max(),np.median(err[:,160:2201]),err[:,160:2201].max())
        if not hi: valid(self.ps,ref,1e-11,1e-7)
        self.filter=np.stack(list(map(kernel,self.ps)))
        fields=['mass_1','mass_2','spin_1z','spin_2z']
        m,n,a,b=(float(np.quantile(self.pe[k],.5)) for k in fields)
        hp,hc=lalsimulation.SimInspiralChooseTDWaveform(
            m*lal.MSUN_SI,n*lal.MSUN_SI,0.,0.,a,0.,0.,b,4e8*lal.PC_SI,
            0.,0.,0.,0.,0.,FS**-1,20.,20.,None,lalsimulation.IMRPhenomD)
        self.wave=(hp.data.data+1j*hc.data.data)*1e21
        self.peak=abs(self.wave).argmax()
    def cut(self,d,lo,hi):
        return self.x[d][np.add.outer(self.loc[:,d],np.arange(lo,hi))]

def labels(i):
    rng=np.random.default_rng(970142+i)
    count=5120
    amp,trial=divmod(rng.permutation(count),1024)
    d=rng.integers(737,1722,count)
    g=rng.integers(-1,2,count)/2
    phi=rng.random(count)*(2*np.pi)
    matrix=np.column_stack((trial,np.take([0.,.05,.10,.20,.50],amp),d,g,phi))
    prefix='blind_'+EVENTS[i][0]
    valid(matrix,tab(prefix+'_key'),0)
    payload=io.BytesIO()
    np.lib.format.write_array(payload,matrix,version=(1,0),allow_pickle=False)
    sha=hashlib.sha256(payload.getbuffer()).hexdigest()
    print('seeded labels',sha)
    assert sha==obj(prefix+'_commit')['labels']
    return matrix

delay=np.arange(737,1722)
ratio=np.array([-.5,0,.5])
def responses(z):
    templates=[]
    for d,w in enumerate(z.filter):
        u=np.correlate(z.wave[z.peak-697:z.peak+190],w,'valid')
        v=np.correlate(z.cut(d,-697,190)[-1],w,'valid')
        basis=np.column_stack([u.real,u.imag])
        a,b=linalg.solve(basis.T@basis,basis.T@v)
        phase=(a-1j*b)*z.wave[z.peak-196:z.peak+111]*signal.windows.tukey(307,.28)
        templates.append([phase.real,phase.imag])
        print('fit',d,a,b)
    # Use Cholesky instead of a symmetric inverse square root. Network norms
    # are invariant under the resulting orthogonal rotation of the basis.
    white=[np.stack([np.convolve(w,u) for u in pair]) for pair,w in zip(templates,z.filter)]
    joined=np.hstack(white)
    L=np.linalg.cholesky(joined@joined.T)
    orth=np.linalg.solve(L,joined)
    valid(orth@orth.T,np.eye(2),1e-12)
    singular=np.linalg.svd(joined,compute_uv=False)
    print('response singular values',singular)
    # Collapse the data FIR and the projection into one length-967 complex correlation.
    kernels=np.stack([np.convolve(w[::-1],x+1j*y) for w,(x,y) in zip(z.filter,np.hsplit(orth,2))])
    assert kernels.shape==(2,967) and white[0].shape==(2,637)
    return np.array(templates),kernels,singular[-1]
def scores(windows,kernels):
    # Circular FFT correlation is linear on the requested valid offsets.
    y=fft.ifft(fft.fft(windows,axis=-1)*fft.fft(kernels.conj(),FS).conj())
    def bank(s):
        return abs(s[:,None,delay-526]+ratio[None,:,None]*s[:,None,2*delay-526])/np.hypot(1,ratio)[None,:,None]
    p=bank(y[:,0]+y[:,1])
    i,j=np.unravel_index(p.reshape(len(p),-1).argmax(1),p.shape[1:])
    flip=bank(y[:,0]-y[:,1]).max(axis=(1,2))
    return np.column_stack([p.max(axis=(1,2)),delay[j],ratio[i],flip]),p
def search(z):
    e=z.name
    templates,kernels,smin=responses(z)
    windows=np.stack([z.cut(d,0,FS) for d in range(2)],axis=1)
    assert np.isfinite(windows).all()
    results,banks=zip(*(scores(chunk,kernels) for chunk in np.array_split(windows,12)))
    r,v=np.vstack(results),np.vstack(banks)
    # Analytic sample indexing check against direct non-FFT cross-correlations.
    for j in (737,1328,1721):
        projs=[np.sum(windows[-1,:,m-526:m+441]*kernels) for m in (j,j*2)]
        valid(v[-1,:,j-737],abs(projs[0]+ratio*projs[1])/np.hypot(1,ratio),1e-7)
    cal=np.sort(v[:-1],axis=0)[922]
    limit=(v[-1]+cal)/(smin*np.hypot(1,ratio[:,None]))
    ix,iy=np.unravel_index(limit.argmax(),limit.shape)
    print('event [max lag g flip] rank fliprank',r[-1],rank(r[:,0]),rank(r[:,3]))
    print('endpoint',limit.max(),delay[iy],ratio[ix],'observed/radius',v[-1,ix,iy],cal[ix,iy])
    truth=tab(e+'_echo_trials')[:,1:]
    print('vs reference: max absolute score error, score correlation, identical winners',abs(r[:,0]-truth[:,0]).max(),np.corrcoef(r[:,0],truth[:,0])[0,1],np.sum(np.all(r[:,1:3]==truth[:,1:3],axis=1)))
    if not z.hi:
        valid(r,truth,2e-6)
        scan=tab(e+'_delay_scan')
        actual=np.column_stack([np.tile(delay,3),np.repeat(ratio,len(delay)),v[-1].ravel(),cal.ravel(),limit.ravel()])
        print('all 2955 cells max |delta|',abs(actual-scan).max(axis=0))
        valid(actual,scan,2e-6)
    chrono=np.argsort(z.time)
    lo,hi=np.split(chrono,2)
    inside=v[hi]<=np.sort(v[lo],axis=0)[461]
    rng=np.random.default_rng(413+z.i)
    random=inside[np.arange(512),rng.integers(3,size=512),rng.integers(985,size=512)]
    quarter=[rank(np.append(r[ii,0],r[-1,0])) for ii in np.split(chrono,4)]
    print('quarter ranks, late random hits, late coverage quantiles',quarter,random.sum(),np.quantile(inside.mean(0),[.05,.5,.95]))
    # Further stress: radii trained on three time quarters and tested on the fourth.
    for held in np.split(chrono,4):
        train=np.setdiff1d(chrono,held)
        cover=v[held]<=np.sort(v[train],axis=0)[int(np.ceil(.9*(len(train)+1)))-1]
        print('leave-quarter-out mean coverage and endpoint cell coverage',cover.mean(),cover[:,ix,iy].mean())
    key=labels(z.i)
    batch=[]
    for chunk in np.split(key,64):
        trials,A,D,g,phi=chunk.T
        data=windows[trials.astype(int)].copy()
        delta=A[:,None,None]*(np.cos(phi)[:,None,None]*templates[:,0]+np.sin(phi)[:,None,None]*templates[:,1])
        for a,t,fac in zip(data,D.astype(int),zip(delta,g)):
            pulse,rel=fac
            a[:,t-196:t+111]+=pulse
            a[:,2*t-196:2*t+111]+=pulse*rel
        batch.append(scores(data,kernels)[0])
    blind=np.vstack(batch)
    cut=np.sort(blind[key[:,1]==0,0])[1014]
    print('blind cut',cut)
    reference=tab('blind_'+e+'_scores')
    print('blind max |score error|, identical winners',abs(blind[:,0]-reference[:,0]).max(),np.sum(np.all(blind[:,1:3]==reference[:,1:3],axis=1)))
    if not z.hi: valid(blind,reference,2e-6)
    for a in np.unique(key[:,1]):
        hits=(key[:,1]==a)&(blind[:,0]>cut)
        local=hits&(abs(blind[:,1]-key[:,2])<=8)
        print('A, hits, localized (zero is dummy)',a,hits.sum(),local.sum())
        if not z.hi:
            b=obj('blind_'+e+'_recovery')['by_amplitude'][str(a)]
            assert b['n']==hits.sum() and b['within_8_samples']==local.sum()
            k=hits.sum()
            ci=[special.betaincinv(k,1025-k,.025),special.betaincinv(k+1,1024-k,.975) if k<1024 else 1.]
            valid(ci,b['binomial95'],1e-10)
    return r[:,0]
if __name__=='__main__':
    verify_inputs()
    trials=[]
    for i in range(2):
        z=Experiment(i,'16' in sys.argv)
        trials.append(search(z))
        del z
    a,b=trials
    family=np.maximum(a,b)
    print('family max, rank, p, GW150914 background wins',family[-1],rank(family),rank(family)/1025,(a[:-1]<b[:-1]).sum())
    print('first only, second only, both exceed family threshold',sum((a[:-1]>=family[-1])&(b[:-1]<family[-1])),sum((b[:-1]>=family[-1])&(a[:-1]<family[-1])),sum(np.minimum(a,b)[:-1]>=family[-1]))
    print('pairing sensitivity rank range under all cyclic shifts',np.quantile([1+sum(np.maximum(a[:-1],np.roll(b[:-1],i))>=family[-1]) for i in range(1024)],[0,.5,1]))
