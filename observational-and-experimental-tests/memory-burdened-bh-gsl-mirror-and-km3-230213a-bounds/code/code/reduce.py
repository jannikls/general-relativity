"""Optional reduction from the original HDMSpectra distribution."""
if not __debug__: raise SystemExit("run without -O")
import numpy as np, json, h5py, hashlib
from pathlib import Path
assert hashlib.sha256(Path('scratch/HDMSpectra-master/data/HDMSpectra.hdf5').read_bytes()).hexdigest() == "eadd6db3ab353bfee92bc4d6d83d5efafac3474dd58ad6e97ba1a6dd6db21c82"
# exact state counts incl. both charge signs already in table
def state(ch,p):
 if ch=='high_quarks':return 1,3
 if ch=='high_leptons':return 1,1
 if ch=='high_higgs' or abs(p)>=3900:return 0,1
 return 2,8 if abs(p)%100==21 else 1
def load():
 with h5py.File('scratch/HDMSpectra-master/data/HDMSpectra.hdf5') as h:
    ds=h['delta_coeff']; out=[];counts=np.zeros(3); delta=[]
    for ch in ['high_quarks','high_gauge','high_higgs','high_leptons']:
        db=h[ch]; ids=db['high_flavors'][:]
        for spin in range(3):
            weights=np.array([c if i==spin else 0 for i,c in [state(ch,p) for p in ids]])
            if not any(weights):continue
            counts[spin]+=weights.sum()
            for fin in [12,-12,14,-14,16,-16,22,11,-11,2212,-2212]:
                t=0 if abs(fin) in [12,14,16] else (1 if fin==22 else 2)
                u=str(fin);x=db['x_'+u][:].astype(float);x[0]=1e-6
                F=np.einsum('i,ijk->jk',weights,db['FF_'+u][:]);Q=db['Q_'+u][:].astype(float)
                out.append((t,spin,x,Q,F))
                for i,p in enumerate(ids):
                    k=f'{p}_2_{fin}'
                    if weights[i] and k in ds:delta.append((t,spin,ds['Q'][:],weights[i]*ds[k][:]))
    assert list(counts)==[4,90,24],counts
    return out,delta
out,delta=load()
def arrays(seq):
 return [[int(t),int(i),*[v.tolist() for v in x]] for t,i,*x in seq]
Path('data/kernels.json').write_text(json.dumps([arrays(out),arrays(delta)],allow_nan=False,separators=(',',':'))+'\n')
