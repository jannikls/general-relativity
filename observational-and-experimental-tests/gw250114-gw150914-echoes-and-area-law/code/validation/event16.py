"""Replace only on-source samples by live 16 kHz decimations.
Preserve the 4 kHz calibration so all four channels have a uniform comparison.
"""
from independent import *
from secondary import whiter,freq,design
from parts import tasks,HTTPFile
for i in [0,1]:
    z=Experiment(i)
    for d,letter in enumerate('HL'):
        path,rel,pin=next(t for t in tasks() if t[0].parent.name=='16' and t[0].name.startswith(letter+'-') and ('O4b' in t[1])==(i==0))
        data=path if path.exists() else HTTPFile(path,rel)
        with h5py.File(data,'r') as h:
            t=EVENTS[i][2]-EVENTS[i][1]
            raw=h['strain/Strain'][(t-6)*16384:(t+7)*16384]
        assert len(raw)==13*16384 and np.isfinite(raw).all()
        y=signal.decimate(raw,4,zero_phase=True)*1e21
        z.x[d][(t-6)*FS:(t+7)*FS]=y
    _,kernels,smin=responses(z)
    windows=np.stack([z.cut(d,0,FS) for d in range(2)],axis=1)
    r,p=[np.concatenate(col) for col in zip(*(scores(c,kernels) for c in np.array_split(windows,12)))]
    u=np.max((p[-1]+np.sort(p[:-1],axis=0)[922])/np.hypot(1,ratio[:,None])/smin)
    print(z.name,'16k refitted event max, lag, ratio, rank, endpoint',*r[-1,:3],rank(r[:,0]),u)
    valid(u,obj(z.name+'_echo')['upper90'],1e-7)
    W=list(map(whiter,z.ps))
    mass=np.median(z.pe['final_mass'])
    modes=design(freq(mass,np.median(z.pe['final_spin'])))
    for h in [4,6,8,10.5,12,16,20]:
        t=round(h*mass*lal.MTSUN_SI*FS)
        power=np.zeros(2)
        for d in range(2):
            A=W[d]@modes
            b=W[d]@z.cut(d,t,t+256)[-1]
            for j,n in enumerate([2,4]):
                co=np.linalg.lstsq(A[:,:n],b,rcond=None)[0]
                power[j]+=np.linalg.norm(A[:,:n]@co)**2
        print(z.name,h,'16k event 220, gain',power[0],power[1]-power[0])
        valid(power[1]-power[0],obj(z.name+'_ring')['fits'][str(h)]['delta']['observed'],2e-4)
