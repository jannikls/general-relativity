"""Use the unweighted generator p P E. The original launch L p P E remains a control.
The dynamical coefficients still include L from the perturbed particle Hamiltonian.
"""
import settings
import evolution as ev
import numpy as np
from suite import cases
from pathlib import Path
import json
runs={name:kw for name,kw in cases.items() if kw.get('kind')!='cold'}
runs['matched32']=dict(N=32,dt=1,static=600,nE=6,density=5,nmax=5,degree=2)
def run(kw):
    d=dict(dt=2,stop=8000,carrier=5,static=400,nE=5,density=3,nmax=6,nangle=96,degree=3,outer=5100,kind='warm')
    d.update(kw)
    st=ev.Star(d['static'])
    m=ev.Mesh(d['N'],st.metric,d['carrier'],d['outer'])
    orb=ev.orbits(st,m,*(d[k] for k in ('nE','density','nmax','nangle','degree')))
    # Rows are ordered by centre, then energy, then harmonic. Remove L only
    # from initial v, which uses (nu f_H + f_L) times the generator projection.
    nr=round(3.97*d['density']*d['N'])
    centers=1.03+(3.97/nr)*(.5+np.arange(nr))
    R=centers[ev.strength(centers)>1.e-18]
    angular_momentum=np.repeat(np.sqrt(st.ell(R)),d['nE']*(2*d['nmax']+1))
    assert np.min(angular_momentum)>0 and angular_momentum.shape==orb[-1].shape
    orb[-1]/=angular_momentum
    x=np.array(ev.warm_run(m,orb,d['dt'],d['stop'],d['kind']=='free'))
    info=dict(config=d,star=st.info,launch='p P E',modes=len(orb[2]),point=m.r[m.rc],rmax=m.r[-1])
    info.update(ev.stats(x))
    return info,x
def save(name,info,x):
    root=Path('evidence/packet')
    root.mkdir(exist_ok=True,parents=True)
    print(name,json.dumps(info),flush=True)
    np.savetxt(root/(name+'.csv'),x,fmt='%.15e',header='t curl shear projection point')
    (root/(name+'.json')).write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
    import sys
    for name in sys.argv[1:] or runs:save(name,*run(runs[name]))
