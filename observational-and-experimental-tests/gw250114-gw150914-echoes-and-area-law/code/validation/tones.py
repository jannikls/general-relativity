"""Exploratory only. No echo selection or recalibrated upper limits."""
from independent import *
from scipy.stats import spearmanr
for i in [0,1]:
    z=Experiment(i)
    _,kernel_pair,_=responses(z)
    windows=np.stack([z.cut(d,0,FS) for d in range(2)],axis=1)
    chrono=z.time.argsort()
    adjacent=np.diff(z.time[chrono])==1
    # Sum PSD-weighted contributions of the response to each detector.
    Fz=np.fft.rfft(np.stack([kernel_pair.real,kernel_pair.imag]),n=16384)
    power=((abs(Fz)**2).sum(axis=0)*z.ps*.25).sum(axis=0)
    print(z.name,'fraction of predicted projection variance from 59.75,60,60.25 Hz',power[239:242].sum()/power.sum())
    # Remove sin/cos tones in the raw support by a weighted fit to the original samples.
    # Hann weights reduce spectral leakage. Do not mix in primary or padded samples.
    t=np.arange(211,3883)/FS
    for tones in [[],[60],[60,180]]:
        alt=windows.copy()
        if tones:
            exp=np.exp(2j*np.pi*np.outer(t,tones))
            basis=np.column_stack([exp.real,exp.imag])
            seg=alt[:,:,211:3883]
            w=signal.windows.hann(len(t))
            coeff=seg@((w[:,None]*basis)@np.linalg.inv(basis.T@(w[:,None]*basis)))
            seg-=coeff@basis.T
        r=np.vstack([scores(c,kernel_pair)[0] for c in np.array_split(alt,16)])
        s=r[chrono,0]
        print('regressed Hz, event, rank, median, adjacent Spearman',tones,r[-1,0],rank(r[:,0]),np.median(s),spearmanr(s[:-1][adjacent],s[1:][adjacent]).statistic)
