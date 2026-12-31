"""Finite-window data analysis. No input from the determinant."""
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
def read(p):
    data=np.genfromtxt(p,delimiter=',',names=True)
    assert len(data) in (9,401,1001) and np.array_equal(data['t'],(1 if p.parent.name=='initial' else 8)*np.arange(len(data)))
    assert np.all(np.isfinite(data.view(float)))
    return data
def fit(d,col='curl',t0=1600,t1=3200):
    mask=(d['t']>=t0)&(d['t']<=t1)
    t=d['t'][mask]; a=np.log(abs(d[col][mask]))
    b,c=np.polyfit(t,a,1)
    return b, np.max(np.abs(a-b*t-c)),(a[-1]-a[0])
def calc(p):
    d=read(p)
    ans=[fit(d,k)[0] for k in ('curl','shear','center_curl','core34','core34shear')]
    ans+=[fit(d,'curl',t,t+800)[0] for t in (1600,2400)]
    ans+=list(fit(d)[1:])
    ans+=[d['curl'][-1],d['constraint'][-1]/d['Gnorm'][-1],
          d['jet'][-1]/max(1.e-30,d['jet_scale'][-1])]
    return ans
if __name__=='__main__':
    print('case curl shear point inner34 inner34shear first second maxlogerr logratio Z_end con_relative jet_relative')
    for p in sorted((root/'data').glob('*/*.csv')):
        if p.parent.name in ('san','short','initial') or (p.parent.name=='release' and 'dt0.5' not in str(p)): continue
        print(p.stem,*['%.7g'%x for x in calc(p)])
