from pathlib import Path
import numpy as np
from scipy import signal, fft, linalg
import h5py, json, glob, csv, hashlib
import lal, lalsimulation as ls
F=4096
N=1024
EV=['GW250114','GW150914','GW170817']
# integer GPS + fractional detector arrivals in seconds
REF={EV[0]:(1420878141,[.2190,.2165]),EV[1]:(1126259462,[.423,.4161]),EV[2]:(1187008882,[.4,.4])}
def dump(p,x):
    Path(p).write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False,default=lambda y:y.tolist())+'\n')
def rows(p,header,body):
    with open(p,'w') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(header); w.writerows(body)
def q(x):return np.percentile(x,[5,50,95],axis=0)
def rank(obs,bg):
    n=int(np.sum(bg>=obs))
    return dict(observed=obs,ge=n,n=len(bg),p=(1+n)/(1+len(bg)),background_05_50_95=q(bg))
def pe(e):
    p,k=[('NR','bilby-NRSur7dq4_prod-reweighted'),('PE15','C01:Mixed')][EV.index(e)]
    with h5py.File('raw/'+p+'.h5') as f:return f[k+'/posterior_samples'][:]
def area(m,a):return m*m*(1+np.sqrt(1-a*a))
def delay(m,a):
    s=np.sqrt(1-a*a)
    return 4*lal.MTSUN_SI*m*(1+1/s)*np.log(lal.MRSUN_SI*m*(1+s)/1.616255e-35)
def modes(m,a):
    v=lal.CreateCOMPLEX16Vector(2)
    ls.SimIMREOBGenerateQNMFreqV2fromFinal(v,float(m),float(a),2,2,2)
    return np.c_[v.data.real/(2*np.pi),1/v.data.imag]
def imr(m1,m2,s1,s2):
    hp,hc=ls.SimInspiralChooseTDWaveform(m1*lal.MSUN_SI,m2*lal.MSUN_SI,0.,0.,s1,0.,0.,s2,
                400e6*lal.PC_SI,0.,0.,0.,0.,0.,1/F,20.,20.,None,ls.IMRPhenomD)
    y=np.stack([hp.data.data,hc.data.data])*1.e21
    return y,np.argmax(np.linalg.norm(y,axis=0))
def ranges(x):
    return np.flatnonzero(np.diff(np.r_[False,x,False])).reshape(-1,2)
class Data:
    def __init__(self,e):
        self.e=e
        ev=EV.index(e)
        files=sorted(glob.glob('raw/*-'+str([1420877824,1126256640,1187008512][ev])+'-4096.hdf5'))
        assert len(files)==2 and files[0].startswith('raw/H-') and files[1].startswith('raw/L-')
        obs=[]; valid=[]; self.dq={}
        for p in files:
            with h5py.File(p) as a:
                st=a['strain/Strain']; t=int(st.attrs['Xstart'])
                assert st.attrs['Xspacing']==1/F and len(st)==4096*F
                i=a['quality/injections']; d=a['quality/simple']
                assert list(d['DQShortnames'][:4])==[b'DATA',b'CBC_CAT1',b'CBC_CAT2',b'CBC_CAT3']
                assert list(i['InjShortnames'][:3])==[b'NO_CBC_HW_INJ',b'NO_BURST_HW_INJ',b'NO_DETCHAR_HW_INJ']
                x=st[:].astype(float)*1.e21
                good=(d['DQmask'][:]&15==15)&(i['Injmask'][:]&7==7)&np.isfinite(x.reshape(-1,F)).all(1)
                self.dq[p[4:5]]=ranges(good)+t
                obs.append(x);valid.append(good)
        self.t=t; self.x=np.array(obs); good=valid[0]&valid[1]
        gps,frac=REF[e]; self.j=gps-t; self.ix=np.rint(np.array(frac)*F).astype(int)
        assert np.all(good[self.j-5:self.j+3])
        self.origin=self.j*F+self.ix
        self.dq['coincident_seconds']=int(good.sum())
        guard=150 if ev==2 else 12
        good[max(0,self.j-guard):self.j+guard+1]=False
        k=next(lo+3 for lo,hi in ranges(good) if hi-lo>=134)
        self.k=k
        self.f,self.psd=signal.welch(self.x[:,k*F:(k+128)*F],fs=F,window='hann',
                      nperseg=4*F,noverlap=2*F,detrend='constant',average='median')
        self.psd=np.maximum(self.psd,1.e-12)
        good[k-2:k+130]=False
        # BBH analysis supports within [-.30,.98] about H arrival,
        # BNS track uses [-4.6,-1.7]. Separate background grids.
        stride=3 if ev==2 else 1
        cand=np.concatenate([np.arange(lo+(5 if ev==2 else 1),hi-2,stride,dtype=int) for lo,hi in ranges(good)])
        rng=np.random.default_rng(59114+ev)
        self.bg=rng.choice(cand,N,replace=False)
        self.dq.update(psd_start=t+k,psd_end=t+k+128,eligible=len(cand),origin_offset_samples=self.ix,
                       origin_integer_gps=gps,background_stride=stride)
        self.centers=np.r_[self.bg,self.j]*F+self.ix[0]
    def save(self):
        dump('data/'+self.e+'_dq.json',self.dq)
        np.savetxt('data/'+self.e+'_psd.csv',np.c_[self.f,self.psd.T*1.e-42],header='Hz,H1_strain2_Hz,L1_strain2_Hz',
                   comments='',delimiter=',',fmt=['%.2f','%.10e','%.10e'])
        rows('data/'+self.e+'_trials.csv',['trial','GPS_integer','H1_sample','L1_sample'],
             ([i,self.t+g,*self.ix] for i,g in enumerate(self.bg)))
    def pieces(self,d,a,b,on=True):
        j=self.centers[:N+int(on)]+self.ix[d]-self.ix[0]
        return self.x[d,j[:,None]+np.arange(a,b)]
    def fir(self,d):
        # Compact symmetric whitener for second-differenced strain, convolved back.
        f=self.f
        p=self.psd[d]*(2*np.sin(np.pi*f/F))**4
        band=np.sin(.5*np.pi*np.clip((f-32)/18,0,1))**2*np.sin(.5*np.pi*np.clip((560-f)/120,0,1))**2
        w=band*np.sqrt((2/F)/np.maximum(p,1e-32))
        r=164
        h=fft.irfft(w)[np.arange(-r,r+1)]*signal.windows.tukey(2*r+1,.6)
        return np.convolve(h,[-1.,2.,-1.])
