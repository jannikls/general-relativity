"""GW241011 test. No KDE or independence assumption for computing sample tails."""
import h5py, io, tarfile, hashlib
import numpy as np
from fractions import Fraction as R
from scipy.optimize import brentq
def lift(w):
    terms=[float(u).as_integer_ratio() for u in w]
    den=max(b for a,b in terms)
    return [a*(den//b) for a,b in terms]
def inverse(d):
    return brentq(lambda x:-(1+3*x)/(4*x**3)-d,.01,1)
def quantile(x,w):
    i=np.argsort(x)
    return x[i][np.searchsorted(np.cumsum(w[i])/sum(w),[.05,.5,.95])]
def main(n,raw):
    print(n,len(raw),hashlib.sha256(raw).hexdigest())
    with h5py.File(io.BytesIO(raw)) as h:
        k,=[i for i in h if 'siqm_analysis' in i and ':' not in i]
        cols=['dQuadMonS'] if '1param' in n else ['dQuadMon1','dQuadMon2']
        for c in cols:
            pr=h[k+'/priors/analytic/'+c][0].decode()
            print(pr)
            if not ('Uniform(minimum=-500, maximum=500' in pr): raise ValueError('src/highspin.py verification failed at original line 23')
        for g in [k,k+':Resampled']:
            p=h[g+'/posterior_samples']
            s=p['dQuadMon1']; b=p['dQuadMon2']
            if not (np.isfinite(s).all() and np.isfinite(b).all()): raise ValueError('src/highspin.py verification failed at original line 27')
            w=p['weights'] if 'weights' in p.dtype.names else np.ones(len(s))
            if not (w.min()>=0 and np.isfinite(w).all() and w.sum()>0): raise ValueError('src/highspin.py verification failed at original line 29')
            W=lift(w)
            print('group',g,'N',len(s),'Kish',w.sum()**2/(w@w))
            def tail(label,mask,prior=None):
                m=R(sum(x for x,q in zip(W,mask) if q),sum(W))
                print('tail',label,mask.sum(),len(s),m,float(m))
                if prior is not None and 0<m<1:
                    print('BF region/complement',float(m/(1-m)*(1-prior)/prior))
                return m
            for c in cols:
                x=p[c]
                print('marginal',c,'range',min(x),max(x),'5/50/95',quantile(x,w))
                tail(c,x<-1,R(499,1000))
            if len(cols)==1:
                if g==k and len(s)!=13344: raise ValueError('common sample')
                if not (np.array_equal(s,b) and np.array_equal(s,p['dQuadMonS'])): raise ValueError('src/highspin.py verification failed at original line 43')
                if not (min(s)>-1): raise ValueError('src/highspin.py verification failed at original line 44')
                continue
            if not (np.all(s>=-500) and np.all(s<=500) and np.all(abs(b)<=500)): raise ValueError('src/highspin.py verification failed at original line 46')
            idx=s<-1
            tail('both',(s<-1)&(b<-1),R(499,1000)**2)
            tail('primary_half_to_one',(s<-1)&(s>-5),R(4,1000))
            tail('primary_two_thirds_to_one',(s<-1)&(s>-81/32),R(49,32000))
            print('secondary when primary negative K',min(b[idx]),max(b[idx]))
            print('min max(D1,D2)',np.minimum.reduce(np.maximum(s,b)))
            print('spin1 range in tail',min(p['a_1'][idx]),max(p['a_1'][idx]))
            print('conditional x1 percentiles using flat D', [inverse(t) for t in quantile(s[idx],w[idx])])
            if not (min(b[idx])>42 and min(np.maximum(s,b))>-1): raise ValueError('src/highspin.py verification failed at original line 55')
            if g==k:
                if (len(s), int(idx.sum()), min(b[idx])>42.74) != (6827,212,True):
                    raise ValueError('primary sample')
                # Small subsets for a derived count histogram only.
                u=np.linspace(-3,3,121)
                z=np.linspace(-500,500,101)
                np.savetxt('hist.tsv',np.histogram2d(s,b,bins=[u,z])[0].astype(int),fmt='%i',delimiter='\t')
wanted={'data/spin_induced_quadrupole/GW241011_'+s+'_posterior_samples.h5' for s in ['1param','2params']}
with tarfile.open('spin.tar.gz','r|gz') as f:
    for m in f:
        if m.name in wanted:
            main(m.name,f.extractfile(m).read())
            wanted.remove(m.name)
            if not wanted:break
if not (not wanted): raise ValueError('src/highspin.py verification failed at original line 68')
print('GW241011 PASS')
