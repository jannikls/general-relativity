"""Independent resummation and linear-Gaussian fit of the supplied accumulated rows.
All reported light shifts and errors in this file are in thousandths."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable optimized Python (-O, -OO, PYTHONOPTIMIZE).")
import sys,json,math,platform
from pathlib import Path
from fractions import Fraction
from functools import cache
import numpy as np
import scipy
from scipy import linalg as la, integrate, optimize, special
import mpmath as mp
kind,host=sys.argv[1:3]
fields=dict(s='scalar',d='weyl',p='photon')
field=fields[kind]
D=json.loads(Path(f'certificates/density-{host}.json').read_text())
def coeff(f):
    return np.array([float(Fraction(t['coefficients'][f][0]))/np.pi+
        float(Fraction(t['coefficients'][f][1])) for t in D.values()])
cs=coeff('scalar')
c=coeff(field)
file=np.load(f'data/inputs/rows_{kind}.npz')
nu=file['nu']
order=file['S'].argsort()
s=file['S'][order]
rows=file['A'][:,order]
sgn=-1 if kind=='d' else 1
limit,early,late={'s':(33.5,14,18),'d':(36.5,14,18),'p':(20.5,6,8)}[kind]
thresholds=np.unique(np.r_[s[s>=4],4.,7.29,8.7025,9.,9.3025,10.,10.24,11.9025,14.,16.,20.,22.,25.,100.,400.])
def pade(C,l,m,b):
    # Solve the Hankel equations for a unit constant denominator.
    z=np.array([v/math.factorial(k+1+b) for k,v in enumerate(C[1:l+m+2])])
    M=np.array([[z[i-j] if i>=j else 0 for j in range(1,m+1)] for i in range(l+1,l+m+1)])
    Q=np.r_[1.,la.solve(M,-z[l+1:])]
    P=np.convolve(z,Q)[:l+1]
    return np.polynomial.Polynomial(P),np.polynomial.Polynomial(Q)
def member(C,l,m,b,theta=.2):
    # x=s*t rotated off the poles. Adaptive Gauss-Kronrod, not a tabulated fixed rule.
    P,Q=pade(C,l,m,b)
    ray=np.exp(1j*theta)
    def f(u):
        x=u*ray
        t=x/thresholds
        return np.exp(-x)*x**(b+1)*ray*P(t)/Q(t)
    v,err=integrate.quad_vec(f,0,120,epsabs=1e-16,epsrel=3e-13,limit=500)
    return C[0]/thresholds+v/thresholds**2,err,[complex(z) for z in Q.roots()]
def ensemble():
    acc=[];tested=[];labels=[]
    for degree in [4,5]:
        for l in range(degree):
            m=degree-l
            if abs(l-m)>2:continue
            for b in [0,1,2,4]:
                for split in range(2 if kind=='p' else 1):
                    z,err,poles=member(c+2*cs if split else c,l,m,b)
                    if split:
                        w,e2,r2=member(cs,l,m,b)
                        z-=2*w;err+=2*e2;poles+=r2
                    h=z[np.where(thresholds==9.)[0][0]]
                    ambiguity=float(abs(h.imag/h.real))
                    label=[l,m,b,split]
                    tested.append(dict(label=label,ambiguity9=ambiguity,quadrature_estimate=err,
                        poles=[[x.real,x.imag] for x in poles]))
                    if ambiguity<.002:
                        labels.append(label);acc.append(z.real)
    values=np.array(acc)
    reference=np.load(f'data/archive/law_{kind}_7.npz')
    assert labels==reference['lab'].tolist(),(labels,reference['lab'].tolist())
    idx=[np.argmin(abs(thresholds-v)) for v in s if v>=4]
    orig=[np.argmin(abs(reference['s']-v)) for v in s if v>=4]
    mismatch=float(abs(values[:,idx]-reference['mem'][:,orig]).max())
    assert mismatch<1e-12
    return tested,labels,values,mismatch
@cache
def tail(p,start):
    with mp.workdps(40):
        return float(mp.zeta(p,start)),float(-mp.zeta(p,start,1))
def design(first,last,cut,max_s,drop,pm=10,extra=True):
    take=(s<max_s)&((s!=0) if drop else True)
    a=s[take]; mu=np.sqrt(a)
    lm=np.log(np.where(a==0,1.,mu))
    # A full QR, not the original right singular vectors.
    nuis=np.column_stack([np.ones_like(a),a,a*a,a*lm,a*a*lm])
    C=la.qr(nuis/np.linalg.norm(nuis,axis=0),mode='full')[0][:,5:].T
    assert np.max(abs(C@nuis))<1e-10
    k=(nu>first)&(nu<=last)
    e=nu[k][0]; n=nu[k]
    classical=-(.5 if kind=='s' else 1)*nu**2-(1/3 if kind=='p' else 0)
    R=(rows[:,take]-np.outer(classical,mu))@C.T
    z=R[nu<=first].sum(0)-(C@mu/6 if kind=='p' else 0)
    noise=math.sqrt(np.count_nonzero(nu<=first)+1)
    y=np.r_[z/noise,R[k].ravel()]
    light=a<cut
    X=np.zeros((len(y),sum(light))); X[:len(C)]=sgn*C[:,light]/noise
    # Assign the signs to X, so output parameters are the physical ones directly.
    T=[];powers=[]
    for p in range(2,pm+1):
        H,L=tail(p,float(e))
        powerset=[(q,False) for q in range(1,p+4,2)] if p%2==0 else (
            [(q,d) for q in range(6,p+4,2) for d in [True,False]]+
            ([(q,False) for q in range(1,p+1,2)] if extra else []))
        for q,d in powerset:
            u=C@(mu**q); v=C@(mu**q*lm)
            integral=H*v-L*u if d else H*u
            rows_part=(v-np.outer(np.log(n),u) if d else u)*n[:,None]**(-p)
            T.append(np.r_[-integral/noise,rows_part.ravel()])
            powers.append(p)
    Z=np.column_stack([X,np.array(T).T])
    js=np.array([np.argmin(abs(thresholds-v)) for v in a[~light]])
    assert np.max(abs(thresholds[js]-a[~light]))<1e-12
    adjust=np.zeros((len(y),len(js)))
    adjust[:len(C)]=sgn*C[:,~light]/noise
    # Compress row space once using orthogonal transformations before varying hyperparameters.
    Rsmall=la.qr(np.column_stack([Z,y,adjust]),mode='r',check_finite=False)[0][:Z.shape[1]+1+len(js)]
    base=Rsmall[:,:Z.shape[1]]; b0=Rsmall[:,Z.shape[1]]; corrections=Rsmall[:,Z.shape[1]+1:]
    return a[light],base,b0,corrections,js,np.array(powers),len(y)
def fit(first,last,cut,max_s=45,drop=False,pm=10,extra=True):
    light,X,y,W,ix,powers,obs=design(first,last,cut,max_s,drop,pm,extra)
    L=len(light); M=X.shape[1]
    def solve(v,law,report=False):
        if not (-33<v[0]<-10 and -32<v[1]<10 and -8<v[2]<3):return 1e15
        sig,amp,rho=np.exp(v)
        scales=np.r_[np.full(L,.01),amp*rho**(powers-2)]
        design=X*scales
        # Apply the same rotations to the data column, leaving a residual in the last pivot.
        mat=np.zeros((len(y)+M,M+1))
        mat[:len(y),:M]=design
        mat[len(y):,:M]=np.eye(M)*sig
        mat[:len(y),M]=y-W@law[ix]
        R=la.qr(mat,mode='r',overwrite_a=True,check_finite=False)[0][:M+1]
        loss=.5*(R[-1,-1]/sig)**2+np.log(abs(R.diagonal()[:-1])).sum()+(obs-M)*v[0]
        if not report:return loss
        beta=la.solve_triangular(R[:M,:M],R[:M,-1],check_finite=False)
        cov=la.solve_triangular(R[:M,:M],np.eye(M),check_finite=False)
        return dict(log_evidence=float(-loss),kappa_or_first_light=1000*beta[0]*scales[0],
            sigma=sig,sd_first=1000*sig*scales[0]*np.linalg.norm(cov[0]),
            amp=amp,rho=rho,E_1e3=(1000*beta[:L]*scales[:L]).tolist())
    def tune(law):
        guesses=[(1e-11,.007,1.6),(2e-11,.002,3.),(5e-10 if kind=='p' else 3e-12,.001,1.1)]
        opt=min((optimize.minimize(solve,np.log(x),args=(law,),method='Nelder-Mead',
            options=dict(maxiter=420,xatol=.006,fatol=.005)) for x in guesses),key=lambda o:o.fun)
        return opt.x
    v=tune(full[0])
    results=[solve(v,law,True) for law in full]
    report=dict(first=first,last=last,cut=cut,max_s=max_s,drop=drop,pm=pm,extra=extra,
        light_s=light.tolist(),n_heavy=len(ix),members=results)
    if first==late and last==limit and cut==12 and max_s==45 and extra and pm==10:
        report['retuned_last']=solve(tune(full[-1]),full[-1],True)
        alt=full[-1]-2*c[0]/thresholds
        report['flip_c6']=solve(tune(alt),alt,True)
    print(first,last,cut,max_s,drop,pm,extra,'nheavy',len(ix),
          np.round(np.percentile([r['kappa_or_first_light'] for r in results],[0,50,100]),7),results[0]['sigma'],flush=True)
    return report
tested,labels,vals,diff=ensemble()
full=vals[[sum(x[:2])==5 for x in labels]]
print(field,'members',len(labels),len(full),'max law difference',diff,flush=True)
med=np.median(vals,axis=0);half=np.ptp(vals,axis=0)/2
cases=[(first,limit,cut) for cut in (12,14,9) for first in (late,early)]
cases+=[(late,limit-1,12),(late,limit-3,12),(early-2,limit,12),(late,limit,12,28),
        (late,limit,12,45,True),(late,nu[-1],12),(late,limit,12,45,False,8),
        (late,limit,12,45,False,10,False),(late,limit-1,9),(late,limit-3,9)]
fits=[fit(*args) for args in cases]
joint,free=fits[0],fits[10]
a=np.array(joint['retuned_last']['E_1e3'][1:])
b=np.array(free['retuned_last']['E_1e3'])
tests=[]
for v,x,z in zip(free['light_s'],a,b):
    entry=dict(mu=math.sqrt(v),joint=x,withheld=z,pct_shift=100*(z/x-1))
    if v>=6:
        j=np.argmin(abs(thresholds-v))
        entry.update(law=med[j]*1000,pct_law=100*(z/1000/med[j]-1),half_pct=100*half[j]/abs(med[j]))
    tests.append(entry)
r=dict(host=host,python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,field=field,
       tested=tested,labels=labels,law_grid_s=thresholds.tolist(),law_members=vals.tolist(),
       median=med.tolist(),half_range=half.tolist(),max_abs_archive_difference=diff,
       fits=fits,withdrawal=tests)
Path(f'certificates/fit-{kind}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
