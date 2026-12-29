"""Reduce the horizon histories and fit complex models on integer cuts."""
import csv,math,io,os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
DATA=Path(__file__).resolve().with_name('data')

def tab(head,rows):
    s=io.StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow(head.split())
    w.writerows(rows)
    return s.getvalue()
def read(f):
    with open(f) as s:
        rows=[]
        for r in csv.DictReader(s):
            z={a:complex(float(r[a+'re']),float(r[a+'im'])) for a in 'SCDGH'}
            for j in ('v','bi','err','curv','F1','psi0','shear'):z[j]=float(r[j])
            if not rows:c0,g0=z['C'],z['G']
            z['irg']=z['H']+z['C']-c0
            z['gnc']=z['irg']+z['G']-g0
            z['gap']=abs(z['C']-z['D'])
            rows.append(z)
    return rows
def datafiles():
    return sorted(f for f in DATA.glob('*-200.csv') if f.name.startswith(('narrow-','wide-')))
def diagnostics():
    rows=[]
    for f in datafiles():
        t=read(f)
        for v in (10,200):
            a=t[:round(v/t[1]['v'])+1]
            end=a[-1]
            def energy(key):return math.sqrt(sum(x[key]**2 for x in a))
            vals=[end['gap'],max(x['gap'] for x in a),energy('err')/energy('curv'),energy('bi')/energy('curv')]
            for j in ['H','C','G','irg','gnc']:
                vals.extend([end[j].real,end[j].imag])
            rows.append([f.stem,v,*('%.12e'%v for v in vals)])
    return tab('trace v gap maxgap curvature bianchi Hre Him Cre Cim Gre Gim IRGre IRGim GNCre GNCim',rows)
def fits(f):
    """Integer cuts, complex-amplitude fits in a fixed range. No extrapolation."""
    import numpy as np
    a=read(f)
    rate=round(1/a[1]['v'])
    delta=2.050928966177988
    rows=[]
    for kind in ('irg','gnc'):
        y0=np.array([r[kind] for r in a[::rate]])
        for t0,t1 in [(20,200),(40,200),(60,200),(80,200),(100,200),(120,200),(40,150)]:
            v=np.arange(t0,201);x=np.log(v/100)
            y=y0[t0:]
            n=t1-t0+1
            X,Y=x[:n],np.log(abs(y[:n]))
            slope,intercept=np.polyfit(X,Y,1)
            for model in ('power','cosine','quadrature','mean_delta','mean_double'):
                w=delta*(2 if model=='mean_double' else 1)
                u=np.column_stack([np.ones_like(x),np.cos(w*x),np.sin(w*x)])
                if model=='power':u=u[:,:1]
                if model in ('cosine','quadrature'):u=u[:,1:]
                def objective(p,output=False):
                    F=u*np.exp(p*x)[:,None]
                    M=F[:n]
                    phase=0.
                    if model=='cosine':
                        # Single phase, one complex amplitude. Project two real outputs
                        # onto the same real line in the cosine-sine column space.
                        q,r=np.linalg.qr(M)
                        g=q.T@np.column_stack([y[:n].real,y[:n].imag])
                        d=np.linalg.eigh(g@g.T)[1][:,-1]
                        b=np.linalg.solve(r,d)
                        phase=math.atan2(-b[1],b[0])%math.pi
                        F=(F@np.array([np.cos(phase),-np.sin(phase)]))[:,None]
                        M=F[:n]
                    c=np.linalg.lstsq(M,y[:n],rcond=None)[0]
                    e=np.einsum('ij,j->i',F,c)-y
                    rel=lambda s:np.linalg.norm(e[s])/np.linalg.norm(y[s])
                    if not output:return rel(slice(n))
                    return [kind,t0,t1,model,*('%.9g'%j for j in [slope,p,phase,rel(slice(n))]),
                            '%.9g'%rel(slice(n,None)) if n<len(y) else '',
                            *('%.9g'%z for z in np.pad(c,(0,3-len(c))).view(float))]
                p=min((i/20 for i in range(-40,121)),key=objective)
                lo,hi=max(-2,p-.05),min(6,p+.05)
                for _ in range(32):
                    l=(2*lo+hi)/3;r=(lo+2*hi)/3
                    if objective(l)<objective(r):hi=r
                    else:lo=l
                rows.append(objective((lo+hi)/2,True))
    return tab('reference from to model log_slope p phase relative_L2 holdout_L2 a_re a_im b_re b_im c_re c_im',rows)
def richardson():
    rows=[]
    for family,labels in [('joint',['192-8-16','240-10-24','300-12-36']),
                          ('time',['300-12-16','300-12-24','300-12-36'])]:
        histories=[read(DATA / ('wide-'+l+'-200.csv')) for l in labels]
        for t in (10,200):
            for anchor in ('irg','gnc'):
                a,b,c=[h[round(t/h[1]['v'])][anchor] for h in histories]
                ratio=abs(a-b)/abs(b-c)
                q=math.log(ratio,1.5)
                rich=c+(c-b)/(ratio-1)
                rows.append([family,t,anchor,*('%.10g'%x for x in
                    [abs(a-b),abs(b-c),q,abs(rich-c),abs(b-c)/(1.5**4-1),abs(b-c)/abs(c),
                     rich.real,rich.imag])])
    return tab('sequence v reference coarse_mid mid_fine order observed_error fourth_order_error relative_step extrapolated_re extrapolated_im',rows)

def scan_frequency(f):
    import numpy as np
    # Fit the complex log-periodic modulation on a small deterministic frequency grid.
    from scipy.optimize import minimize_scalar
    a=read(f)
    rate=round(1/a[1]['v'])
    rows=[]
    for kind in ('irg','gnc'):
        y0=np.array([r[kind] for r in a[::rate]])
        for t0 in [40,60,80,100,120]:
            x=np.log(np.arange(t0,201)/100)
            y=y0[t0:]
            def profile(w):
                M=np.column_stack([np.ones_like(x),np.cos(w*x),np.sin(w*x)])
                def objective(p):
                    F=M*np.exp(p*x)[:,None]
                    c=np.linalg.lstsq(F,y,rcond=None)[0]
                    return np.linalg.norm(np.einsum('ij,j->i',F,c)-y)/np.linalg.norm(y)
                p=min((i/4 for i in range(-8,25)),key=objective)
                res=minimize_scalar(objective,bounds=(max(-2,p-.25),min(6,p+.25)),method='bounded')
                return (res.fun,res.x)
            w=min((i/10 for i in range(5,81)),key=profile)
            r=minimize_scalar(lambda u:profile(u)[0],bounds=(max(.5,w-.1),min(8,w+.1)),method='bounded')
            e,p=profile(r.x)
            rows.append([kind,t0,200,'%.8f'%p,'%.8f'%r.x,'%.8g'%e])
    return tab('reference from to exponent frequency relative_L2',rows)

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='directory containing the regenerated histories')
    args = parser.parse_args()
    DATA = args.directory.resolve()
    fine = DATA / 'wide-300-12-36-200.csv'
    outputs = {'diagnostics.csv':diagnostics(), 'richardson.csv':richardson(),
               'fits.csv':fits(fine), 'frequency.csv':scan_frequency(fine)}
    for name, result in outputs.items():
        with (DATA / name).open('x') as out:
            out.write(result)
