"""Refit both packet choices. With --live, independently recompute all 31 trajectories."""
import settings, evolution, reference, sys, numpy as np
from pathlib import Path
from suite import cases
for packet,group in [(False,cases),(True,reference.runs)]:
    folder=Path('evidence/packet' if packet else 'evidence')
    for key,kw in group.items():
        data=np.loadtxt(folder/(key+'.csv'))
        assert np.isfinite(data).all() and np.array_equal(data[:,0],np.arange(0,kw.get('stop',8000)+1,8))
        st=evolution.stats(data)
        print(folder,key,'slope',*st['slope'],'gain',*st['gain'],'flips',*st['flips'],'log residual',*st['err'])
        if packet and kw.get('kind')!='free':
            assert np.all(np.diff(abs(data[200:,3:]),axis=0)>0)
        if key in ['warm64','warm48','free48']:
            print('blocks',*[np.polyfit(d[:,0],np.log(d[:,1]),1)[0] for d in [data[i:i+201] for i in [200,400,600,800]]])
        if '--live' in sys.argv:
            info,live=reference.run(kw) if packet else evolution.run(**kw)
            rel=np.linalg.norm(live[:,1:]-data[:,1:],axis=0)/np.linalg.norm(data[:,1:],axis=0)
            assert max(rel)<1e-5
            print('relative differences',*rel,flush=True)
print('PASS')
