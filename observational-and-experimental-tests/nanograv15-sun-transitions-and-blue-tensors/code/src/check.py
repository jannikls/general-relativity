"""Reproducible cross-checks, independent quadrature, stress tests and execution receipts."""
import hashlib,sys,itertools,re,platform
from window import *
from scipy.special import logsumexp
from scipy.integrate import quad
from scipy.stats import qmc
import scipy,flint
if not __debug__: raise RuntimeError('Assertions required')
def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(k): return json.loads((R/(k+'.json')).read_text())
def grid(n): return (np.arange(n)+.5)/n
def main():
    report=dict(python=sys.version.split()[0],platform=platform.machine(),numpy=np.__version__,scipy=scipy.__version__,flint=flint.__version__)
    raw=json.loads(Path('data/sources.json').read_text())
    assert len(raw)==23
    for name,e in raw.items():
        if not name.endswith(".pdf") or (D/name).exists(): assert digest(D/name)==e["sha256"]
    cert=load("arb_reference")
    for p,v in cert["inputs"].items(): assert v==raw[p]["sha256"]
    report["arb_sha256"]=digest(R/"arb_reference.json")
    assert report["arb_sha256"]==load("checks")["arb_sha256"]
    # Timing residual PSD times bin width and the inverse map must agree.
    y=pl(np.array([-14.6]),13/3,F)[0]
    rho2=10**(-29.2)/(12*np.pi**2)*(F/FY)**(-13/3)*FY**(-3)*F[0]
    assert np.allclose(rho(y),np.log10(rho2)*.5,rtol=0,atol=2e-14)
    assert np.allclose(ll(np.zeros(14)),HD[:14,0].sum()) and ll(np.ones(14))==-np.inf
    assert np.all(np.diff(Q,axis=1)>0)
    # Independent midpoint quadrature in log A, gamma.
    s=load('summary'); fit=load('fits')
    a=grid(65536)*7-18
    L=ll(pl(a,13/3,F[:14]))
    z=logsumexp(L)-np.log(len(a))
    # A cumulative sum through a midpoint cell belongs at its right edge.
    edges=np.linspace(-18.,-11.,len(a)+1)
    cumulative=np.r_[0.,np.exp(L-logsumexp(L)).cumsum()]
    report['bh_A_q05_q50_q95']=(10**np.interp([.05,.5,.95],cumulative,edges)).tolist()
    report['bh_midpoint_lnZ']=z
    assert abs(z-s['bh']['hd14']['logZ'])<1e-5
    a=grid(1200)*7-18; L=[]
    for gam in np.array_split(grid(1000)*7,100):
        L.append(ll(pl(np.tile(a,len(gam)),np.repeat(gam,len(a)),F[:14])))
    z=logsumexp(L)-np.log(np.size(L))
    report['pl_midpoint_lnZ']=z
    assert abs(z-s['pl']['hd14']['logZ'])<.002
    # Analytic shape integrals against direct log-frequency quadrature.
    for shape,exact in ((sw,IS),(env,IE)):
        val=quad(lambda u:shape(np.exp(u)),-60,60,epsabs=1e-11,epsrel=1e-11,points=[0])[0]
        assert abs(val-exact)<1.e-10
        report[shape.__name__+'_area']=val
    # Compare fast tensor budget to all original transfer knots at random and boundary points.
    A=qmc.Sobol(2,seed=22728).random_base2(11)
    n=np.r_[4*A[:,0],0.,2.,4.,0.,2.,4.]
    T=np.r_[10**(LO+(9-LO)*A[:,1]),.005,.005,.005,1e9,1e9,1e9]
    for md in [False,True]:
        tag='md' if md else 'hard'
        f,e,I,j,u,p=cutoff(n,T,md,True)
        fast=cutoff(n,T,md)[2]
        error=np.abs(fast/I-1)
        report[tag+'_fast_relative_error_median_max']=np.quantile(error,[.5,1.]).tolist()
        assert max(error)<.002
        # The public lookup grid uses the union of knots, not the fast ratio grid.
        t=np.load(R/('window_'+tag+'.npz'))
        if md: assert np.all(t['box14lo']>=t['box14hi_P1'])
        for i,k in zip(range(0,len(t['n']),7),range(0,len(t['T']),13)):
            exact=cutoff(t['n'][i:i+1],t['T'][k:k+1],md,True)
            assert abs(exact[2][0]/t['I'][i,k]-1)<1e-11
        # Re-evaluate the exact integral on unique retained posterior points nearest the budget.
        a=np.load(R/'samples.npz')[tag]
        x=np.unique(a[:,:3],axis=0)
        _,v=evalmodel(tag,x)
        sel=np.argsort(v['dneff'])[-512:]
        _,v=evalmodel(tag,x[sel],exact=True)
        assert np.all(v['valid']&(v['dneff']<.30))
        report[tag+'_max_exact_DeltaN_in_boundary_subset']=float(max(v['dneff']))
        # Independent prior scan quantifies cut-by-cut survival, including historical LVK screens.
        a=qmc.Sobol(3,seed=40470+md).random_base2(18)
        r=10**(-24+(np.log10(.036)+24)*a[:,0])
        b=4*a[:,1]; t=10**(LO+(9-LO)*a[:,2])
        f,e,I,J,U,P=cutoff(b,t,md)
        l=ll(tensor(b,f,e,F[:14])*r[:,None])
        cuts={'radiation':I*r<UNIT*.3,'LVK':r*J<U,'P1':r*P<1}
        for name,val in zip(['O3','O4a'],limits()):
            slope=np.where(f>=25,b,b-2)
            limit=LVKH**2*np.where(slope>=-1.333,np.interp(slope,*val),2.8e-9)
            cuts[name]=r*J<limit
        cuts['O4flat']=r*J<LVKH**2*2.8e-9
        cuts['joint']=cuts['radiation']&cuts['LVK']
        cuts['flat_joint']=cuts['radiation']&cuts['O4flat']
        cuts['joint_P1']=cuts['joint']&cuts['P1']
        cuts['extends_to_25']=e>=25
        report[tag+'_prior_fraction']={k:x.mean() for k,x in cuts.items()}
        assert np.all(cuts['flat_joint']|~cuts['joint'])
        report[tag+'_O4flat_lnZ_change_same_net']=float(logsumexp(l[cuts['flat_joint']])-logsumexp(l[cuts['joint']]))
        forbidden=cuts['O4flat']&cuts['extends_to_25']
        y=tensor(b,f,e,F[1:2])[:,0]*r
        assert np.all(y[forbidden]<1.e-10)
        report[tag+'_max_y2_if_reaches_25_sample']=float(max(y[forbidden]))
    # Deliberately broad lattice stresses, illustrative corners only.
    test=[]
    for (N,l,sig,_,_),dl,ds,S in itertools.product(LAT,[.9,1.1],[.9,1.1],[120,200]):
        t,b=tw(l*dl,sig*ds,S)
        T=np.geomspace(.005,10,250)
        for dr in [True,False]:
            fs,fe,A,_,*_=peak(T,np.ones_like(T),l*dl,N,t,b,0.,dr)
            E=peak(T,np.ones_like(T),l*dl,N,t,b,1.,dr)[3]
            y=A[:,None]*sw(F/fs[:,None])+E[:,None]*env(F/fe[:,None])
            test.append((b,np.max(y/10**(LOGC-18))))
    report['stress_min_beta_H']=min(a for a,b in test)
    report['stress_max_floor_ratio']=max(b for a,b in test)
    assert report['stress_max_floor_ratio']<1.
    # A finite change in the prior support, estimated from weighted retained draws.
    samples=np.load(R/'samples.npz')
    for key in ['md','hard']:
        m=samples[key];w=m[:,-1]
        z=s[key]['hd14']['logZ']
        report[key+'_lnZ_logr_min_minus12']=z+np.log(w[m[:,0]>=-12].sum()*(np.log10(.036)+24)/(np.log10(.036)+12))
        report[key+'_lnZ_Tmax_100GeV']=z+np.log(w[m[:,2]<=2].sum()*(9-LO)/(2-LO))
    # Contributions of each datum at the reported best points.
    with (R/'bin_scores.csv').open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(['bin','Hz']+list(fit))
        for i,f in enumerate(F[:14]): w.writerow([i+1,f]+[v['bins'][i] for v in fit.values()])
    (R/'checks.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2)); print('PASS')
if __name__=='__main__': main()
