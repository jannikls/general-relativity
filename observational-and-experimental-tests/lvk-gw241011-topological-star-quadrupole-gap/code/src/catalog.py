"""Read LVK archives without running downloaded code. Only derived summaries leave the worker."""
import gzip, io, json, zipfile, tarfile, hashlib, csv, re, platform
from fractions import Fraction
import numpy as np, scipy, h5py
from scipy.stats import gaussian_kde
from scipy.integrate import cumulative_trapezoid as cum
from scipy.optimize import brentq
from scipy.signal import fftconvolve
print(platform.python_version(),np.__version__,scipy.__version__,h5py.__version__)
def table(name,cols):
    f=open(name+'.tsv','w')
    t=csv.writer(f, delimiter='\t',lineterminator='\n')
    t.writerow(cols.split())
    return t
ev=table('events','analysis member column weighted N Kish min q05 median q95 max tail_fraction_exact tail branch_vs_rest resampled_tail')
hi=table('population','analysis field N below_m500 below_m1 tail q05 median q95 above_p500')
jo=table('common','analysis method q05 median q95 tail branch_vs_rest B_Kerr_vs_full B_Kerr_vs_branch B_Kerr_vs_flat_x x05_flat_D x50_flat_D x95_flat_D x05_flat_x x50_flat_x x95_flat_x')
sl=table('slice','analysis method xmin unconditional_mass B_Kerr_vs_truncated_D B_Kerr_vs_truncated_x x05_flat_x x50_flat_x x95_flat_x')
def exact_tail(x,w):
    if w is None:return Fraction(int((x < -1).sum()),len(x))
    # Every stored IEEE float is dyadic. Lift all weights to a common denominator.
    terms=[float(u).as_integer_ratio() for u in w]
    den=max(b for a,b in terms)
    weights=[a*(den//b) for a,b in terms]
    return Fraction(sum(a for a,s in zip(weights,x<-1) if s),sum(weights))
def population(k,j,x):
    x=np.asarray(x)
    if not (np.isfinite(x).all()): raise ValueError('src/catalog.py verification failed at original line 28')
    hi.writerow([k,j,len(x),(x<-500).sum(),(x<-1).sum(),float(exact_tail(x,None)),*np.percentile(x,[5,50,95]),(x>500).sum()])
def event(k,name,col,x,w,alt):
    if not (np.all(np.isfinite(x)&(x>=-500)&(x<=500))): raise ValueError('src/catalog.py verification failed at original line 31')
    p=exact_tail(x,w)
    isw=w is not None
    if w is None:w=np.ones(len(x))
    if not (np.isfinite(w).all() and (w>=0).all() and w.sum()>0): raise ValueError('src/catalog.py verification failed at original line 35')
    ne=w.sum()**2/(w@w)
    o=x.argsort()
    q=x[o][np.searchsorted(w[o].cumsum()/w.sum(),[.05,.5,.95])]
    ev.writerow([k,name,col,isw,len(x),ne,x.min(),*q,x.max(),str(p),float(p),float(p/(1-p)*Fraction(501,499)),alt])
    return x,w
def delta(x):return -(1+3*x)/(4*x**3)
def invert(d):return brentq(lambda x:delta(x)-d,.01,1)
def analyze(k,method,d,y):
    # Piecewise-linear density on the stated grid, zero outside it.
    if not (y.min()>=0 and y.max()>0): raise ValueError('src/catalog.py verification failed at original line 45')
    z=cum(y,d,initial=0)
    y=y/z[-1]
    z=z/z[-1]
    q=np.array([.05,.5,.95])
    p=np.interp(-1,d,z)
    qd=np.interp(q,z,d)
    f0=np.interp(0,d,y)
    xb=np.array([invert(s) for s in np.interp(p*q,z,d)])
    x=np.linspace(invert(-500),1.,200001)
    px=np.interp(delta(x),d,y,left=0,right=0)
    zx=cum(px,x,initial=0)
    xu=np.interp(q*zx[-1],zx,x)
    row=[k,method,*qd,p,(p/(1-p))*(501/499),1000*f0,499*f0/p,(1-x[0])*f0/zx[-1],*xb,*xu]
    jo.writerow(row)
    for xmin in [.5,2/3]:
        r=np.linspace(xmin,1,100001)
        cz=cum(np.interp(delta(r),d,y),r,initial=0)
        weight=p-np.interp(delta(xmin),d,z)
        sl.writerow([k,method,xmin,weight,(-1-delta(xmin))*f0/weight,
                     (1-xmin)*f0/cz[-1],*np.interp(q*cz[-1],cz,r)])
    print(k,method,' '.join('%.7g'%v for v in row[2:]))
    return qd
def catalog(k,data):
    # Approximation following release scripts and grids. Input file order fixed.
    d=np.linspace(-100 if k=='GWTC3' else -200,100,1000)
    y=np.ones_like(d)
    for x,w in data:
        if k!='GWTC3':
            kde=gaussian_kde(x,weights=w)
            g=np.linspace(x.min(),x.max(),1001)
            pdf=kde(g)+kde(-1000-g)+kde(1000-g)
            cdf=pdf.cumsum()/pdf.sum()
            x=np.interp(rng.random_sample(100000),cdf,g,left=0,right=1)
        y*=gaussian_kde(x)(d)
    q=analyze(k,'release_grid',d,y)
    target={'GWTC3':[-32.7,-16,-2.4],'Phenom':[-27.3,-13.6,-1.9],'EOB':[-85.1,-31.9,-3.1]}[k]
    if max(abs(q-target)) > .30: raise ValueError('macro agreement')
    print('quantile offsets from rounded DCC values',q-np.array(target))
    # Independent deterministic weighted Scott kernels. Linear binning with reflection at prior edges.
    for factor,step in [(.5,.025),(1,.05),(1,.025),(2,.025)]:
        d=np.linspace(-500,500,round(1000/step)+1)
        y=np.ones_like(d)
        for x,w in data:
            h=gaussian_kde(x,weights=w).covariance[0,0]**.5*factor
            if not (h>10*step): raise ValueError('src/catalog.py verification failed at original line 89')
            pos=(x+500)/step
            i=np.minimum(pos.astype(int),len(d)-2)
            v=pos-i
            m=np.bincount(i,w*(1-v),minlength=len(d))+np.bincount(i+1,w*v,minlength=len(d))
            m[0]*=2
            m[-1]*=2
            r=int(np.ceil(10*h/step))
            ker=np.exp(-.5*(np.arange(-r,r+1)*step/h)**2)
            dens=fftconvolve(np.pad(m,r,mode='reflect'),ker,mode='valid')
            y*=np.maximum(0,dens/dens.max())
        analyze(k,'Scott_x%g_step%g'%(factor,step),d,y)
rng=np.random.RandomState(2863)
with tarfile.open('SIM3.tar.gz') as t,zipfile.ZipFile('sim3.zip') as z:
    def read(n):return np.loadtxt(gzip.GzipFile(fileobj=t.extractfile(n)))
    for field in ('pop','mu'):
        population('GWTC3',field,read('sim/hier_analysis/cache/sim/O1O2O3/sym_'+field+'.txt.gz'))
    data=[]
    for name in sorted(i for i in z.namelist() if i.endswith('sym_prior.h5')):
        if '190412m_pv2' in name:continue
        with h5py.File(io.BytesIO(z.read(name))) as h:
            keys=[v for v in h if 'posterior_samples' in h[v]]
            if not (len(keys)==1): raise ValueError('src/catalog.py verification failed at original line 111')
            g=keys[0]+'/posterior_samples'
            a=h[g]['dQuadMonS']
            b=read('sim/sim_dkappa_sym_GW'+name.split('_')[1][1:]+'.dat.gz')
            if not (np.array_equal(np.sort(a),np.sort(b)) and 'weights' not in h[g].dtype.names): raise ValueError('src/catalog.py verification failed at original line 115')
            data.append(event('GWTC3',name+':'+g,'dQuadMonS',a,None,'-'))
    if not (len(data)==13): raise ValueError('src/catalog.py verification failed at original line 117')
    print('13/13 sorted HDF5 columns equal the DCC series exactly')
    catalog('GWTC3',data)
for k,key,col,short,n in [('Phenom','siqm_analysis_xphm','dQuadMonS','phenom',15),('EOB','fti_dkappaS','dchi_kappaS','fti',6)]:
    with tarfile.open('SIM4.tar.gz') as t,zipfile.ZipFile(k+'.zip') as z:
        j=json.load(t.extractfile('SIM/hier/hier_post_sim_'+short+'.json'))
        for field in ('pop','mu'):population(k,field,j[field])
        data=[]
        for name in sorted(i for i in z.namelist() if i.endswith('.h5')):
            with h5py.File(io.BytesIO(z.read(name))) as h:
                g=key+'/posterior_samples'
                s=h[g]
                a=s[col]
                w=s['weights'] if 'weights' in s.dtype.names else None
                alt=key+':ResampledWindow/posterior_samples'
                res=np.mean(h[alt][col]<-1) if alt in h else '-'
                data.append(event(k,name+':'+g,col,a,w,res))
        if not (len(data)==n): raise ValueError('src/catalog.py verification failed at original line 134')
        catalog(k,data)
print('catalog PASS')
