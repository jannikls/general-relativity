"""Diagnose dependence and outliers. Descriptive ablations only."""
from independent import *
from scipy import stats
def test(i):
    z=Experiment(i)
    _,k,smin=responses(z)
    windows=np.stack([z.cut(d,0,FS) for d in range(2)],axis=1)
    peak=np.concatenate([scores(c,k)[0][:,0] for c in np.array_split(windows,12)])
    ordered=np.argsort(z.time)
    adj=np.diff(z.time[ordered])==1
    def dependence(x):
        a,b=x[ordered[:-1][adj]],x[ordered[1:][adj]]
        return np.corrcoef(a,b)[0,1],stats.spearmanr(a,b).statistic
    print(z.name,'adjacent Pearson/Spearman',dependence(peak))
    print('top scores, GPS & single-detector projections at winning delay')
    det=fft.ifft(fft.fft(windows,axis=-1)*fft.fft(k.conj(),FS).conj())
    for j in np.argsort(peak[:-1])[::-1][:4]:
        _,D,g,_=scores(windows[j:j+1],k)[0][0]
        v=abs(det[j,:,int(D)-526]+g*det[j,:,int(2*D)-526])/np.hypot(1,g)
        print(j,z.time[j]+EVENTS[i][1],peak[j],D,g,v)
    f=np.arange(8193)/4
    power=sum((abs(np.fft.rfft(k.real,n=16384))**2+abs(np.fft.rfft(k.imag,n=16384))**2)*z.ps*.25)
    top=np.argsort(power)[-5:][::-1]
    print('PSD weighted expected single-lag E|s|^2, fractions inside 32-560 Hz and 50-440 Hz',power.sum(),power[(f>=32)&(f<=560)].sum()/power.sum(),power[(f>=50)&(f<=440)].sum()/power.sum())
    print('top frequencies, fractional expected power',f[top],power[top]/power.sum())
    # Are adjacent maxima tracking a narrow detector component?
    taper=signal.windows.hann(FS,sym=False)
    col=np.abs(fft.rfft(np.diff(windows,n=2,axis=2)*taper[1:-1],n=FS,axis=2))
    for d in range(2):
        xf=stats.rankdata(col[:-1,d,32:561],axis=0)
        yf=stats.rankdata(peak[:-1])
        corr=np.corrcoef(xf.T,yf)[-1,:-1]
        print('detector, strongest rank correlation with event-window amplitude (1 Hz bin), rho',d,corr.argmax()+32,corr.max())
    # Change time spacing without score vetoes. Use a simple greedy 4s minimum.
    chosen=[]
    for j in ordered:
        if not chosen or z.time[j]>=z.time[chosen[-1]]+4: chosen.append(j)
    _,values=scores(windows[-1:],k)
    cal=np.concatenate([scores(c,k)[1] for c in np.array_split(windows[chosen],6)])
    r=np.sort(cal,axis=0)[int(np.ceil(.9*(len(chosen)+1)))-1]
    print('4s thinning: n, rank, endpoint',len(chosen),rank(np.append(peak[chosen],peak[-1])),np.max((values[0]+r)/np.hypot(1,ratio[:,None])/smin))
    # With one trial removed the order changes to 922.
    p=np.concatenate([scores(c,k)[1] for c in np.array_split(windows[:-1],10)])
    r=np.partition(np.delete(p,peak[:-1].argmax(),axis=0),921,axis=0)[921]
    print('drop one largest: endpoint',np.max((values[0]+r)/np.hypot(1,ratio[:,None])/smin))
    for u in ['power220','delta']:
        ix=0 if u=='power220' else 1
        table=tab(z.name+'_ring_trials')[:,1+ix::2].max(axis=1)
        hottest=np.argsort(table[:-1])[::-1][:3]
        print('top',u,hottest,z.time[hottest]+EVENTS[i][1],table[hottest])
for j in range(2): test(j)
