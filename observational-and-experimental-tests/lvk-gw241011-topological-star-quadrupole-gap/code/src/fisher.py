"""Declared Kerr tangent experiment. Exact rational audit of selected finite weight matrices."""
import numpy as np, sympy as sp, lal, lalsimulation as ls, scipy, csv, hashlib
from scipy.optimize import brentq
from functools import lru_cache
print('lal',lal.__version__,'lalsimulation',ls.__version__,'numpy',np.__version__,'scipy',scipy.__version__,'sympy',sp.__version__)
@lru_cache(None)
def ground(det):
    p=lal.CreateREAL8FrequencySeries('s',lal.LIGOTimeGPS(0),0,.01,lal.DimensionlessUnit,100001)
    name={'ET':'EinsteinTelescope','CE':'CosmicExplorer'}[det]
    fn=getattr(ls,'SimNoisePSD'+name+'P1600143')
    status=fn(p,1)
    if status != 0: raise ValueError('src/fisher.py verification failed at original line 11')
    print(name,'PSD SHA256',hashlib.sha256(p.data.data.astype('<f8').tobytes()).hexdigest())
    return np.arange(p.data.length)*.01,p.data.data.copy()
def noise(det,f):
    if det!='LISA':
        F,S=ground(det)
        if not (f.min()>=F[0] and f.max()<F[-1]): raise ValueError('src/fisher.py verification failed at original line 17')
        return np.interp(f,F,S)
    L=2.5e9
    z=2*np.pi*f*L/lal.C_SI
    met=(1.5e-11)**2*(1+(.002/f)**4)
    acc=(3e-15)**2*(1+(.0004/f)**2)*(1+(f/.008)**4)
    inst=10/(3*L**2)*(met+2*(1+np.cos(z)**2)*acc/(2*np.pi*f)**4)*(1+.6*z*z)
    gal=9e-45*f**(-7/3)*np.exp(-f**.138-221*f*np.sin(521*f))*(1+np.tanh(1680*(.00113-f)))
    return inst+gal
def phase(f,m,n,a,b,D=0.):
    # Return reference phase, quadrupole tangent at 2PN and heating tangent.
    X=m/(m+n); Y=1-X; nu=X*Y
    v=(np.pi*lal.MTSUN_SI*(m+n)*f)**(1/3)
    l=np.log(v)
    params=lal.CreateDict()
    for insert in (ls.SimInspiralWaveformParamsInsertdQuadMon1,ls.SimInspiralWaveformParamsInsertdQuadMon2):
        insert(params,D)
    p=ls.SimInspiralTaylorF2AlignedPhasing(m*lal.MSUN_SI,n*lal.MSUN_SI,a,b,params)
    point=sum((p.v[j]+p.vlogv[j]*l+p.vlogvsq[j]*l*l)*v**(j-5) for j in range(8))
    h=X**3*a*(1+3*a*a)+Y**3*b*(1+3*b*b)
    g=4*np.pi*h+X**4*(1+3*a*a)*(1+np.sqrt(1-a*a))+Y**4*(1+3*b*b)*(1+np.sqrt(1-b*b))
    so=(a*X*(73*X+45*Y)+b*Y*(73*Y+45*X))/3
    T=3/(128*nu)*(-10*h*l/3-5*v**2*h*(952*nu+995)/168+5*v**3*l*(-4*g+h*so)/3)
    Q=-75/(64*nu*v)*((X*a)**2+(Y*b)**2)
    return point+T,Q,T,p.v[4],p.v[6]
def rational_check(A,inv,jid):
    # Lift the actual whitened matrix to dyadics before taking any dot products.
    cols=[]; den=[]
    for col in A.T:
        pairs=[float(a).as_integer_ratio() for a in col]
        d=max(t for s,t in pairs)
        den.append(d)
        cols.append([s*(d//t) for s,t in pairs])
    def entry(i,j):
        return sp.Rational(sum(x*y for x,y in zip(cols[i],cols[j])),den[i]*den[j])
    G=sp.Matrix(len(cols),len(cols),entry)
    if not (all(G[:i,:i].det(method='domain-ge')>0 for i in range(1,len(cols)+1))): raise ValueError('src/fisher.py verification failed at original line 53')
    C=G.inv(method='DM')
    if not (G*C==sp.eye(len(cols))): raise ValueError('src/fisher.py verification failed at original line 55')
    J=C[-2:,-2:].inv()
    err=max(abs(float(C[i,i])/inv[i,i]-1) for i in range(len(cols)))
    if not (err<1e-4): raise ValueError('src/fisher.py verification failed at original line 58')
    with open('rational_fisher.tsv','a') as out:
        print(jid,hashlib.sha256(A.astype('<f8').tobytes()).hexdigest(),J[0,0],J[0,1],J[1,1],sep='\t',file=out)
    print(jid,'exact dyadic Gram and inverse verified, max relative variance difference',err)
    return np.array(C.tolist(),float)
def invert(d):
    if d>=-1:return 1.
    return brentq(lambda x:-(1+3*x)/(4*x**3)-d,1e-9,1.)
def experiment(det,a,b,N=16384,eps=.0003,variant='base',audit=False):
    m,n,dist,low=(8e5,4e5,10000.,1e-5) if det=='LISA' else (20.,10.,500.,3. if det=='ET' else 5.)
    M=(m+n)*lal.MTSUN_SI
    mc=M*(m*n/(m+n)**2)**.6
    f4=(5/(256*4*31557600))**(3/8)*mc**(-5/8)/np.pi
    low=max(low,f4)
    vmax=.32 if variant=='short' else 1/np.sqrt(6)
    high=vmax**3/(np.pi*M)
    f=np.geomspace(low,high,N+1)
    psd=noise(det,f)
    if not (np.all(np.isfinite(psd) & (psd>0))): raise ValueError('src/fisher.py verification failed at original line 76')
    df=f*np.log(high/low)/N
    df[[0,-1]]*=.5
    amp=np.sqrt(5/24)*np.pi**(-2/3)*mc**(5/6)*f**(-7/6)/(dist*1e6*lal.PC_SI/lal.C_SI)
    w=2*amp*np.sqrt(df/psd)
    rho=np.linalg.norm(w)
    ref,Q,T,q4,q6=phase(f,m,n,a,b)
    alt,_,_,r4,_=phase(f,m,n,a,b,1)
    v=(np.pi*M*f)**(1/3)
    if not (np.max(abs(Q*v-(r4-q4)))<1e-12): raise ValueError('src/fisher.py verification failed at original line 85')
    if variant=='plus3PN':Q=alt-ref
    def nuisance(j,h):
        u=[m,n,a,b]
        if j<2:u[j]*=np.exp(h)
        else:u[j]+=h
        return phase(f,*u)[0]
    cols=[np.ones_like(f),2*np.pi*f]
    for j in range({'fixedspin':2,'fixedintrinsic':0}.get(variant,4)):
        u=lambda h:nuisance(j,h)
        cols.append((u(-2*eps)-8*u(-eps)+8*u(eps)-u(2*eps))/(12*eps))
    blind=a==b==0
    if not blind:cols.append(Q)
    cols.append(T)
    A=w[:,None]*np.column_stack(cols)
    norms=np.linalg.norm(A,axis=0)
    _,s,Vh=np.linalg.svd(A/norms,full_matrices=False)
    if not (s[-1]>s[0]*1.e-12): raise ValueError('src/fisher.py verification failed at original line 102')
    inv=((Vh.T/s**2)@Vh)/np.outer(norms,norms)
    if audit:inv=rational_check(A,inv,det+'_'+variant)
    st=np.sqrt(inv[-1,-1])
    if blind:
        ans=[np.inf,st,np.nan,0,1/st,1/st,np.nan,0,3*st*rho,np.inf,np.nan,np.nan,np.nan]
    else:
        cov=inv[-2:,-2:]
        sd=np.sqrt(cov[0,0])
        J=np.linalg.inv(cov)
        aa,bb,cc=J[0,0],J[0,1],J[1,1]
        z=lambda d:np.sqrt(aa*d*d-2*bb*d+cc)
        dstar=min(-1,bb/aa)
        ans=[sd,st,cov[0,1]/(sd*st),1/sd,1/st,z(-1),dstar,invert(-3*sd),3*st*rho,3*sd*rho,z(dstar),3*rho/z(dstar),z(-5)]
    return [det,a,b,variant,N,eps,dist,low,high,rho,s[0]/s[-1],*ans]
with open('rational_fisher.tsv','w') as f:print('case\tdesign_sha256\tJ11\tJ12\tJ22',file=f)
with open('fisher.tsv','w') as f:
    tab=csv.writer(f,delimiter='\t',lineterminator='\n')
    tab.writerow('det chi1 chi2 variant N eps Mpc flow fhigh rho condition sigmaD sigmaH corr zDedge zH zJointEdge Dmin x3D rho3H rho3D zJointMin rho3Joint zJointHalf'.split())
    for d in ['LISA','ET','CE']:
        for a,b in [(.2,.1),(.6,.3),(0.,0.)]:
            row=experiment(d,a,b,audit=a==.2)
            tab.writerow(row)
            print(d,a,'rho cond sd sh corr jointmin',*(row[i] for i in (9,10,11,12,13,21)))
            for n,e,tag in [(8192,.0003,'mesh'),(16384,.00015,'step')]:
                check=experiment(d,a,b,n,e,tag)
                tab.writerow(check)
                for j in ([12] if a==0 else [11,12,21]):
                    if not (abs(check[j]/row[j]-1)<.01): raise ValueError((d, a, j, check[j], row[j]))
            if a>0:
                for v in ['fixedspin','fixedintrinsic','short','plus3PN']:tab.writerow(experiment(d,a,b,variant=v))
print('Fisher PASS')
