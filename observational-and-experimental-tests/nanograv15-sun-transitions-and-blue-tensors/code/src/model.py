"""Numerical model in Hz, GeV and h^2 Omega. Execute from the run root."""
if not __debug__: raise SystemExit('Assertions required. Run without -O or PYTHONOPTIMIZE.')
from pathlib import Path
import numpy as np
from scipy.special import beta as B
from scipy.optimize import brentq
import io,zipfile,functools
D=Path('data/raw')
H100=1e5/3.0856775814913673e22
FY=1/(365.25*86400)
F0=.05*299792458/(2*np.pi*3.0856775814913673e22)
AS=2.1e-9
RMAX=.036
UNIT=5.6e-6
LVKH=.679
IR=1e-12
def read_kde(proc):
    with zipfile.ZipFile(D/'ceffyl_data.zip') as z:
        def arr(name):
            path,=[n for n in z.namelist() if '{'+proc+'}' in n and n.endswith('/'+name+'.npy')]
            return np.load(io.BytesIO(z.read(path)),allow_pickle=False)
        f,x,d=arr('freqs'),arr('log10rhogrid'),arr('density')[0]
        assert np.allclose(f,f[0]*np.arange(1,31),rtol=1.e-12,atol=0.)
        assert np.max(abs(x-np.linspace(-9,-4,10000)))<1.e-12
        z0=(np.exp(d[:,:-1])+np.exp(d[:,1:])).sum(1)*np.diff(x)[0]/2
        assert np.max(abs(z0-1))<.002
        return f,x,d-np.log(z0[:,None])
F,X,HD=read_kde('hd')
fc,xc,CP=read_kde('cp')
assert np.array_equal(fc,F)
LOGC=np.log10(8*np.pi**4*F**5/(H100**2*F[0]))
def rho(y): return (np.log10(np.maximum(y,1e-200))-LOGC[:y.shape[-1]])/2
def bins(y,proc='hd',eps=0.):
    d=HD if proc=='hd' else CP
    r=rho(y)
    u=np.clip((r+9)*(9999/5),0,9999)
    j=np.minimum(u.astype(int),9998)
    i=np.arange(r.shape[-1])
    v=d[i,j]+(u-j)*(d[i,j+1]-d[i,j])
    if eps: v=np.logaddexp(np.log1p(-eps)+v,np.log(eps/5))
    return np.where(r>-4,-np.inf,v)
def ll(y,proc='hd',eps=0.): return bins(y,proc,eps).sum(-1)
def pl(a,g,f):
    return 2*np.pi**2/(3*H100**2)*FY**2*10**(2*a[:,None])*(f/FY)**(5-np.asarray(g).reshape(-1,1))
def sw(x): return x**3*(7/(4+3*x*x))**3.5
def env(x): return 3.8*x**2.8/(1+2.8*x**3.8)
IS=.5*(7/4)**3.5*(4/3)**1.5*B(1.5,2)
IE=2.8**(-2.8/3.8)*np.pi/np.sin(np.pi*2.8/3.8)
TT,GR,_,GS,_=np.loadtxt(D/'standardmodel2018.dat').T
_,FF,TF,_,_=np.loadtxt(D/'transferfunction.dat').T
def degrees(T):
    return np.interp(T,TT,GR),np.interp(T,TT,GS)
def horizon(T):
    gr,gs=degrees(T)
    return np.sqrt(np.pi**2*gr/90)*T/2.435e18*(2.34865e-13)*(3.931/gs)**(1/3)/(2*np.pi*6.582119569e-25)
def trans(f): return np.exp(np.interp(np.log(f),np.log(FF),np.log(TF)))
def lvk(n):
    v=[np.interp(n,*np.loadtxt(D/('UL_array_'+k+'_final.txt')).T) for k in ('O3','O4a')]
    return LVKH**2*np.minimum(np.minimum(*v),2.8e-9)
# Linear interpolation in log-frequency and log transfer. Segment integral is elementary.
def exprel(z):
    return np.expm1(z)/np.where(z==0,1,z)+(z==0)
def kernel(n,fmax):
    f=np.r_[IR,FF[(FF>IR)&(FF<fmax)],fmax]
    p=trans(f)*(f/F0)**n
    return np.sum(p[:-1]*np.diff(np.log(f))*exprel(np.diff(np.log(p))))
def table():
    # return I(f,n) = integral / [(f/f0)^n T(f)] on a regular auxiliary grid
    a=np.linspace(np.log(IR),np.log(100.),8193)
    b=np.log(trans(np.exp(a)))
    ans=np.empty((801,len(a)))
    for i,n in enumerate(np.linspace(0,4,len(ans))):
        y=b+n*(a-a[0])
        ans[i]=np.r_[0,np.cumsum(np.exp(y[:-1])*np.diff(a)*exprel(np.diff(y)))]/np.exp(y)
    return ans
@functools.lru_cache(None)
def kernel_grid(): return table()
def tint(n,f):
    u=n*200
    v=8192*np.log(f/IR)/np.log(100/IR)
    assert np.all((v>=0)&(v<=8192))
    i=np.minimum(u.astype(int),799)
    j=np.minimum(v.astype(int),8191)
    u=u-i
    v=v-j
    A=kernel_grid()
    return (1-u)*((1-v)*A[i,j]+v*A[i,j+1])+u*((1-v)*A[i+1,j]+v*A[i+1,j+1])
@functools.lru_cache(None)
def limits():
    return [np.loadtxt(D/('UL_array_'+k+'_final.txt')).T for k in ('O3','O4a')]
def cutoff(n,T,md=False,exact=False):
    """Output at r=1. MD section holds the entry transfer fixed at f_R."""
    fr=horizon(T)
    edge=fr*np.exp(5 if md else 0)
    power=AS*(fr/F0)**n
    peak=power*trans(fr)
    I=(AS*np.array([kernel(x,y) for x,y in zip(n,fr)]) if exact else peak*tint(n,fr))
    if md: I+=peak*5*exprel(5*(n-2))
    y25=np.where(25<=fr,AS*(25/F0)**n*trans(25),
                 np.where(25<=edge,peak*(25/fr)**(n-2),0))
    slope=np.where(25<=fr,n,n-2)
    u0,u1=[np.interp(slope,*a) for a in limits()]
    # Only use slope arrays in range. Otherwise fall back to the flat screen.
    ul=LVKH**2*np.where(slope>=-1.333,np.minimum(2.8e-9,np.minimum(u0,u1)),2.8e-9)
    return fr,edge,I,y25,ul,AS*(edge/F0)**n
def tensor(n,fr,edge,f):
    t=f/fr[:,None]
    return np.where(f>edge[:,None],0.,np.where(t<=1,trans(f),trans(fr)[:,None]/t**2))*AS*(f/F0)**n[:,None]
RANKS=np.array([3,4,5,6,7,8,9,10,30])
def lattice(N):
    l=.360*N*N-1.88
    s=.0182*N*N-.194
    if N==3: return 1.175,.0200
    if N in [4,5,8,10]:
        i=[4,5,8,10].index(N)
        l=N*N*[.2392,.2875,.3356,.3347][i]
        s=N*N*[.00623,.01033,.01554,.01619][i]
    return l,s
def tw(l,s,S=160):
    c=16*np.pi*s**3/(3*l*l)
    if c>=S*4/27: return np.nan,np.nan
    t=brentq(lambda x:x*(1-x)**2-c/S,2/3,1)
    return t,S*(2*t/(1-t)-1)
LAT=np.array([[N,*lattice(N),*tw(*lattice(N))] for N in RANKS])
def peak(T,q,l,N,t,b,wall,dr):
    gr,gs=degrees(T)
    ad=30*l/(4*np.pi**2*2*(N*N-1)*t**4)
    at=ad*q/(1+q)
    K=at/(1+at)
    kd=ad/(.73+.083*np.sqrt(ad)+ad)
    Ks=(1-wall)*kd*K
    Ke=wall*K
    # T is the SM redshift temperature, after prompt thermalization if visible
    R=1+q*(1+ad) if dr else 1.
    red=gr/100*(100/gs)**(4/3)*R
    shift=T/100*np.sqrt(gr/100*R)*(100/gs)**(1/3)*b
    fs=1.9e-5*shift
    fe=1.65e-5*.62/(1.8-.1+1)*shift
    dur=(8*np.pi)**(1/3)/b/np.sqrt(np.maximum(.75*Ks,1e-40))
    ups=1-1/np.sqrt(1+2*dur)
    Asw=2.65e-6/b*Ks**2*red*ups
    Ae=1.67e-5/b**2*Ke**2*.11/1.42*red
    extra=q*(1+ad)*gr/1.75*(10.75/gs)**(4/3) if dr else np.zeros_like(q)
    return fs,fe,Asw,Ae,extra,at,ad,ups
LO=np.log10(.005)
def bounds(name):
    if name=='bh': return [('logA',-18,-11)]
    if name=='pl': return [('logA',-18,-11),('gamma',0,7)]
    if name in ['hard','md']: return [('logr',-24,np.log10(RMAX)),('n',0,4),('logT',LO,9)]
    if name.startswith('shape'): return [('logpeak',-13,-5),('logf',-10,-6)]
    b=[('logT',LO,1),('logq',-3,0)]
    if 'relax' in name: b+=[('t',.35,1),('logb',np.log10(3),5)]
    if 'mix' in name: b+=[('wall',0,1)]
    if 'plus' in name: b+=[('logA',-18,-11)]
    return b
def evalmodel(name,x,f=F[:14],rank=2,exact=False):
    """x is a batch in physical coordinates. Return spectrum, external checks and diagnostics."""
    m=len(x)
    a=x[:,0]
    z=np.zeros(m)
    if name in ['bh','pl']:
        g=x[:,1] if name=='pl' else np.full(m,13/3)
        return pl(a,g,f),dict(dneff=z,valid=z==0)
    if name in ['hard','md']:
        r,n,T=10**a,x[:,1],10**x[:,2]
        fr,e,I,w,u,P=cutoff(n,T,name=='md',exact)
        return tensor(n,fr,e,f)*r[:,None],dict(dneff=I*r/UNIT,valid=w*r<u,y25=w*r,ul=u,fr=fr,edge=e,Pmax=P*r)
    if name.startswith('shape'):
        h,g=10**a,10**x[:,1]
        fun,norm=(sw,IS) if name=='shape_sw' else (env,IE)
        y=h[:,None]*fun(f/g[:,None])
        v=h*fun(25/g)
        return y,dict(dneff=h*norm/UNIT,valid=v<LVKH**2*2.8e-9,y25=v)
    N,l,s,t,b=LAT[rank].T
    T,q=10**a,10**x[:,1]
    j=2
    if 'relax' in name: t,b=x[:,2],10**x[:,3]; j=4
    wall=x[:,j] if 'mix' in name else float('env' in name)
    fs,fe,A,E,dr,at,ad,ups=peak(T,q,l,N,t,b,wall,'_dr' in name)
    y=A[:,None]*sw(f/fs[:,None])+E[:,None]*env(f/fe[:,None])
    v=A*sw(25/fs)+E*env(25/fe)
    if 'plus' in name: y+=pl(x[:,-1],13/3,f)
    gw=(A*IS+E*IE)/UNIT
    return y,dict(dneff=gw+dr,valid=(v<LVKH**2*2.8e-9)&(at<=1),gw=gw,extra=dr,y25=v,
                  alpha=at,alphaD=ad,ups=ups,fs=fs,fe=fe,Asw=A,Aenv=E)
