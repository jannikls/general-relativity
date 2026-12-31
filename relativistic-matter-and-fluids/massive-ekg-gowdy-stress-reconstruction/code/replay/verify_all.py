"""Recompute checks and CSVs from scratch."""
if not __debug__:
    raise SystemExit("Assertions required; remove -O")
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.special import jv,yv
from scipy.integrate import quad_vec
from coupled_pde import L, MU, solve, compare, pulses, dx, avg
import verify_massive_ekg
import rates
import massive_benchmark

ROOT = Path(__file__).resolve().parent
def table(name,rows):
    with (ROOT/(name+'.csv')).open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)

def bessel():
    N = 192
    x = L*np.arange(N)/N
    k = (2*np.pi/L)*np.array([1.,3.,5.])
    basis = lambda j:np.array([.22,.13,-.08])[:,None]*k[:,None]**j*np.cos(
        k[:,None]*x+np.array([.3,.8,1.1])[:,None]+j*np.pi/2)
    def exact(t):
        s = 1+t
        f = np.pi/2*(jv(0,k)*yv(0,k*s)-yv(0,k)*jv(0,k*s))
        u = np.pi*k/2*(-jv(0,k)*yv(1,k*s)+yv(0,k)*jv(1,k*s))
        return np.array([.07*np.log(s)+avg(f,basis(0)),.07/s+avg(u,basis(0)),avg(f,basis(1))])
    def ht(t):
        return .5*(1+t)*(exact(t)[1:]**2).sum(axis=0)
    times = [1.,7.,24.]
    rows = []
    for t,(y,o) in zip(times,solve(exact(0)[1:2],np.ones(1),0.,times,cfl=.45)):
        H,err = quad_vec(ht,0.,t,epsabs=2e-13,epsrel=2e-13,norm='max')
        diff = abs(y-np.vstack([exact(t),H,0*H])).max(axis=1)
        print('Bessel',t,diff,err,flush=True)
        assert max(*diff,err,o['momentum'],o['grad'])<1e-10
        rows.append(dict(t=t,phi=diff[0],u=diff[1],w=diff[2],H=diff[3],logc=diff[4],
                         quad_estimate=err,momentum=o['momentum'],gradient=o['grad']))
    table('bessel',rows)

def independent():
    """Fourier method of lines + RK4, no evolved gradient and no log c state."""
    N = 768
    v,wt = pulses(2,N)
    def rate(t,y):
        f,p,H,h = y[:2],y[2:4],y[-2],y[-1]
        s = t+1
        c = np.exp(h-H)
        w = dx(f)
        mass = MU**2*np.exp(2*H)/np.sqrt(s)
        kin = s*c*c/2*avg(wt,p*p+w*w)
        pot = s*c*c/2*mass*avg(wt,f*f)
        return np.vstack([c*p,dx(c*w)-p/s-c*mass*f,kin+pot,kin-pot])
    t1 = 6.
    y,_ = next(solve(v,wt,MU,[t1],cfl=.55))
    target = np.vstack([y[:4],y[-2],y[-2]+y[-1]])
    errs = []
    for count in (768,1536,3072,6144):
        z = np.vstack([0*v,v,0*v])
        dt = t1/count
        for i in range(count):
            t = i*dt
            a = rate(t,z)
            b = rate(t+dt/2,z+a*dt/2)
            c = rate(t+dt/2,z+b*dt/2)
            d = rate(t+dt,z+c*dt)
            z += dt/6*(a+2*b+2*c+d)
        errs.append(dict(steps=count,max_error=abs(z-target).max()))
    print('Fourier RK4',errs,flush=True)
    assert errs[-1]['max_error']<2e-9 and errs[-1]['max_error']<errs[0]['max_error']/15
    table('independent',errs)

def experiment():
    samples,conv,inverses,series = [],[],[],[]
    times = [3.,6.,12.,24.,36.,48.,60.,72.,84.,96.]
    for n in (2,3):
        _,wt = pulses(n,96*n)
        data = []
        for factor in (1,2,4):
            N = 96*n*factor
            print('space',n,N,flush=True)
            data.append([a for t,wt,a in compare(n,N,times,cfl=1.)])
        keys = ['theta2','K','Tyy','h','H','c','B']
        def difference(a,b,step):
            return {k:float(abs(a[k]-b[k][...,::step]).max()) for k in keys}
        for i,t in enumerate(times):
            for j in (0,1):
                a,b = data[j][i],data[j+1][i]
                conv.append(dict(n=n,t=t,kind='space+time',fine=96*n*2**(j+1),
                            momentum=b['momentum'].max(),grad=b['grad'].max(),**difference(a,b,2)))
            o = data[-1][i]
            assert max(o['momentum'].max(),o['grad'].max())<2e-8
            assert np.all(o['c']<=1+1e-12) and o['c'].min()>0
            x = N//8
            th,K,h = (o[key][:,x] for key in ('theta2','K','h'))
            ratio = o['B'][x]
            jensen = np.log(np.dot(wt,np.exp(-2*(h[:-1]-np.dot(wt,h[:-1])))))
            assert abs(np.log(ratio)-jensen+2*o['delta_h'][x])<2e-14
            samples.append(dict(n=n,t=t,theta2_avg=np.dot(wt,th[:-1]),theta2_sc=th[-1],
                 K_avg=np.dot(wt,K[:-1]),K_sc=K[-1],B=ratio,Bmin=o['B'].min(),Bmax=o['B'].max(),
                 log_jensen=jensen,delta_h=o['delta_h'][x],max_phi_difference=o['field_diff'],
                 min_speed=o['c'].min(),logB_over_t=np.log(ratio)/t))
            for a in range(len(h)):
                series.append(dict(n=n,t=t,branch=str(a) if a<len(wt) else 'sc',
                           **{k:o[k][a,x] for k in keys[:-1]},h_over_t=h[a]/t))
        for k in keys:
            errors = [max(difference(a,b,2)[k] for a,b in zip(u,v)) for u,v in zip(data,data[1:])]
            print(n,k,errors,flush=True)
            assert errors[1]<errors[0]/4 and errors[1]<3e-6
        # Same grid, different dt, from original data.
        for t,wt,o in compare(n,192*n,times,cfl=.5):
            err = difference(data[1][times.index(t)],o,1)
            conv.append(dict(n=n,t=t,kind='time',fine=192*n,momentum=o['momentum'].max(),
                             grad=o['grad'].max(),**err))
            assert max(err.values())<2e-9
            space = difference(o,data[-1][times.index(t)],2)
            conv.append(dict(n=n,t=t,kind='space',fine=N,
                             momentum=data[-1][times.index(t)]['momentum'].max(),
                             grad=data[-1][times.index(t)]['grad'].max(),**space))
            assert max(space.values())<3e-6
        # Consecutive late stroboscopic samples. Use fine synthetic data and a coarser inverse.
        m = len(wt)
        def matrix(rows):
            return np.array([o['Tyy'][:-1,o['B'].size//8] for o in rows[-(m-1):]])
        F,G = matrix(data[-1]),matrix(data[1])
        delta = F[:,:-1]-F[:,[-1]]
        sigma = np.linalg.svd(delta,compute_uv=False)
        err = np.linalg.norm(delta-(G[:,:-1]-G[:,[-1]]),2)
        q = np.linalg.solve(G[:,:-1]-G[:,[-1]],np.einsum('ij,j->i',F,wt)-G[:,-1])
        fit = np.r_[q,1-q.sum()]
        print('inverse',sigma,err,fit,flush=True)
        assert sigma[-1]>100*err and abs(wt-fit).max()<2e-5
        inverses.append(dict(n=n,first_time=times[-(m-1)],last_time=times[-1],sigma_min=sigma[-1],
                        cond=sigma[0]/sigma[-1],matrix_change=err,weight_error=max(abs(wt-fit))))
        assert max(o['field_diff'] for o in data[-1])>.01
        assert min(o['B'][N//8] for o in data[-1])<.9995 and max(o['B'][N//8] for o in data[-1])>1.001
        for name,rows in zip(('comparison','convergence','inverse','branches'),(samples,conv,inverses,series)):
            table(name,rows)

if __name__ == '__main__':
    print(sys.version,flush=True)
    verify_massive_ekg.verify()
    bessel()
    independent()
    table("doublet",massive_benchmark.check())
    for name,rows in zip(("rates","massless"),rates.run()):
        table(name,rows)
    experiment()
    print('All checks passed')
