"""Independent calculation using only the public numerical inputs."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import numpy as np
from scipy.special import roots_legendre,exprel
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import qmc
if not __debug__: raise RuntimeError('checks require assertions')
raw=Path('data/raw')
np.set_printoptions(precision=11,linewidth=150)
with ZipFile(raw/'ceffyl_data.zip') as archive:
    assert archive.testzip() is None
    def load(var):
        item,=[p for p in archive.namelist() if '{hd}' in p and p.split('/')[-1]==var+'.npy']
        print('member',repr(item))
        return np.load(BytesIO(archive.read(item)),allow_pickle=False)
    grid=load('log10rhogrid')
    frequencies=load('freqs')
    density=load('density').squeeze()
assert density.shape==(30,10000) and np.isfinite(density).all()
assert np.all(np.diff(grid)>0) and (grid[0],grid[-1])==(-9,-4)
np.testing.assert_allclose(frequencies/frequencies[0],np.arange(1,31),rtol=1.e-14)
norm=np.trapezoid(np.exp(density),grid)
print('row area bounds',norm.min(),norm.max())
assert np.max(abs(norm-1))<.002
lp=density[:14]-np.log(norm[:14,None])
f=frequencies[:14]
mpc=3.0856775814913673e22
H=100000/mpc
pi=np.pi
yr=31557600.
C=8*pi**4*frequencies**5/(H*H*f[0])
minimum=C*1e-18
def integrate_segments(x,v):
    return np.diff(x)*np.exp(v[:-1])*exprel(np.diff(v))
def cdf(x,v):
    c=np.r_[0,np.cumsum(integrate_segments(x,v))]
    def evaluate(t):
        k=np.clip(np.searchsorted(x,t)-1,0,len(x)-2)
        return (c[k]+np.exp(v[k])*(t-x[k])*exprel(np.interp(t,x,v)-v[k]))/c[-1]
    return evaluate
def loglik(y):
    val=0.
    for i,power in enumerate(np.moveaxis(y,-1,0)):
        coord=np.log10(np.maximum(power,1.e-200)/C[i])*.5
        val+=np.interp(coord,grid,lp[i],right=-np.inf)
    return val
def astro(gamma,posterior=False):
    # The residual (not Omega) gives x_i = log10 A + offset_i.
    offsets=.5*np.log10(f[0]*yr**3/(12*pi**2)*(f*yr)**(-gamma))
    upper=min(-11.,grid[-1]-max(offsets))
    shifts=(grid[:,None]-offsets).ravel()
    x=np.r_[-18.,np.sort(shifts[(shifts>-18.)&(shifts<upper)]),upper]
    v=sum(np.interp(x+off,grid,row) for off,row in zip(offsets,lp))
    if posterior:
        F=cdf(x,v)
        print('fixed A quantiles',10**np.array([brentq(lambda a:F(a)-p,x[0],upper) for p in [.05,.5,.95]]))
    return np.sum(integrate_segments(x,v))/7
if __name__=='__main__':
    fixed=astro(13/3,True)
    print('fixed lnZ',np.log(fixed),'floor',lp[:,0].sum())
    for count in [96,192,384,768]:
        x,w=roots_legendre(count)
        free=.5*np.dot(w,[astro(3.5*(1+u)) for u in x])
        print('Gauss order',count,'free lnZ',np.log(free),'BF',free/fixed)
    assert abs(free/fixed-5.79)<.005
# Tensors: integrate separately by Gauss quadrature in log f on subintervals.
therm,rho,entropy=np.loadtxt(raw/'standardmodel2018.dat',usecols=(0,1,3),unpack=True)
freq,D=np.loadtxt(raw/'transferfunction.dat',usecols=(1,2),unpack=True)
pivot=299792458/(40*pi*mpc)
def thermal(T):
    return np.interp(T,therm,rho),np.interp(T,therm,entropy)
def fr(T):
    g,h=thermal(T)
    return T*2.34865e-13*(3.931/h)**(1/3)*np.sqrt(g/90)/(2*2.435e18*6.582119569e-25)
def trans(k):
    return np.exp(np.interp(np.log(k),np.log(freq),np.log(D)))
def marginal(i,p):
    return cdf(grid,lp[i])(.5*np.log10(p/C[i]))
lo,hi=np.array([[C[i]*10**(2*brentq(lambda z:cdf_i(z)-prob,-9,-4,xtol=1e-14))
    for i,cdf_i in enumerate(cdf(grid,v) for v in lp)] for prob in [.025,.975]])
slope=np.diff(np.log(D))/np.diff(np.log(freq))
print('min transfer slope',slope.min(),'transfer minimum',D.min(),'transfer max',D.max())
k=trans(f)
print('bin 2 low growth, low Y bound, high growth, post MD, min D/D2, mass',
 (f[1]/pivot)**.75,.036*2.1e-9*k[1]*(f[1]/pivot)**.75,(25/f[1])**.75,(25/f[1])**.75/np.exp(10),D.min()/k[1],marginal(1,1e-10))
print('pair thresholds CDFs',marginal(0,4.6e-10),marginal(7,3.5e-9),'Y8/Y1 required vs ceiling',lo[7]/hi[0],(f[7]/f[0])**1.15*k[7]/k[0],'P=1 ceiling',k[7]/np.exp(5.75))
assert slope.min()>-.85 and lo[7]>3.5e-9 and hi[0]<4.6e-10
for name in ['O3','O4a']:
    a,b=np.loadtxt(raw/('UL_array_'+name+'_final.txt'),unpack=True)
    print(name,'flat Omega, h2Omega, table range',b[a==0],b[a==0]*.679**2,a[0],a[-1])
print('numerical T(f14)',brentq(lambda t:fr(t)-f[-1],1.,2.))
def gap(n):
    z=2.1e-9*(f/pivot)**n*k
    return np.log(min(.036,min(hi/z))/max(1e-24,max(lo/z)))
print('tilt crossings',brentq(gap,0,2),brentq(gap,2,4))
for r,n,T,length in [(1.35e-12,2.25,1.2,0),(.0011,1.1,.7,5),(3.3e-12,2.2,.65,5)]:
    R=fr(T)
    E=R*np.exp(length)
    def power(x): return r*2.1e-9*(x/pivot)**n
    def spec(x): return power(x)*trans(np.minimum(x,R))*np.minimum(1,R/x)**2*(x<=E)
    u=np.log(np.r_[1e-12,freq[freq<R],R,([E] if length else [])])
    nodes,weights=roots_legendre(16)
    width=np.diff(u)*.5
    integral=width@(spec(np.exp(u[:-1,None]+width[:,None]*(1+nodes)))@weights)
    Y=spec(f)
    inside=(lo<=Y)&(Y<hi)
    print('example',r,n,T,'fr edge',R,E,'DeltaN',integral/5.6e-6,'PT',power(E),'lnL',loglik(Y),
          'bands',inside.sum(),'fail ids',np.flatnonzero(~inside)+1,'Y25',spec(25.))
    if not length:
        print('bin  Hz  2.5%  prediction  97.5%  CDF')
        for j,y in enumerate(Y): print(j+1,f[j],lo[j],y,hi[j],marginal(j,y))
        print('hard r intercepts',r*max(lo/Y),r*min(hi/Y),'budget only',r*5.6e-6*.3/integral)
        assert inside.all() and power(E)<1 and integral<.226*5.6e-6
# Thin-wall: solve a cubic for fractional supercooling instead of bisection.
N=np.array([3,4,5,6,7,8,9,10,30])
L=.360*N**2-1.88
sig=.0182*N**2-.194
L[0],sig[0]=1.175,.0200
for j,l,s in [(1,.2392,.00623),(2,.2875,.01033),(5,.3356,.01554),(7,.3347,.01619)]:
    L[j],sig[j]=l*N[j]**2,s*N[j]**2
def sw(z):
    return z**3/((4+3*z*z)/7)**3.5
def collision(z):
    return 3.8/(z**(-2.8)+2.8*z)
areas=np.array([quad(lambda x:g(np.exp(x)),-45,45,points=[0],epsabs=1e-12,epsrel=1e-12)[0] for g in (sw,collision)])
print('shape areas',areas)
def transition(j,T,t,q,b,w,dark):
    # Work with energy shares relative to SM. w is the fraction assigned to walls.
    g,h=thermal(T)
    a=15*L[j]/(4*pi**2*(N[j]**2-1)*t**4)
    release=q*a
    total=1+q+release
    alpha=release/(1+q)
    K=release/total
    collision_share=w*K
    fluid=(1-w)*K/(1+.083/np.sqrt(a)+.73/a)
    age_inverse=b*np.sqrt(.75*fluid)/np.cbrt(8*pi)
    suppression=1-np.sqrt(age_inverse/(2+age_inverse))
    radiation=total if dark else 1.
    dilution=g*radiation*np.cbrt(100/h)**4/100
    scale=1.e-7*T*np.sqrt(g*radiation)*np.cbrt(100/h)*b
    fs,fe=.19*scale,.165*(.62/2.7)*scale
    A=(2.65e-6*fluid**2*suppression/b)*dilution
    B=(1.67e-5*.11/1.42)*(collision_share/b)**2*dilution
    gw=(areas[0]*A+areas[1]*B)/5.6e-6
    relic=(q+release)*g/1.75*np.cbrt(10.75/h)**4 if dark else 0.
    return fs,fe,A,B,gw,relic,alpha
def sky(freqs,peaks):
    a,b,u,v=(np.asarray(x)[...,None] for x in peaks[:4])
    return u*sw(freqs/a)+v*collision(freqs/b)
def frac_over_T(j,T,t,cap):
    g,h=thermal(T)
    a=15*L[j]/(4*pi**2*(N[j]**2-1)*t**4)
    q=cap*1.75/(g*(1+a))*np.cbrt(h/10.75)**4
    return np.clip(1+np.log10(q)/3,0,1)
temps=np.unique(np.r_[.005,therm[(therm>.005)&(therm<10)],10.])
print('N L sigma t b aD alpha(q1) peakSWmax peakENVmax supremum_sample_ratio dark_fraction(noGW)')
survival=[]
for j in range(len(N)):
    c=pi*sig[j]**3/(30*L[j]**2)
    dx,=[x for x in np.roots([1,-1,0,c]) if 0<x<1/3]
    t=1-dx
    b=320/dx-480
    a=15*L[j]/(4*pi**2*(N[j]**2-1)*t**4)
    maxima=[]
    for dark in (True,False):
        ac=transition(j,temps,t,1,b,0,dark)
        co=transition(j,temps,t,1,b,1,dark)
        y=sky(frequencies,ac)+sky(frequencies,co)
        maxima.append([ac[2].max(),co[3].max(),(y/minimum).max()])
    fraction=np.trapezoid(frac_over_T(j,temps,t,.30),np.log(temps))/np.log(2000)
    survival.append(fraction)
    print(N[j],L[j],sig[j],t,b,a,a/2,*np.max(maxima,axis=0),fraction)
    assert b>4000 and a<.19 and np.max(maxima,axis=0)[-1]<1
print('DR non-GW survival, predicted thin lnZ',np.mean(survival),np.log(np.mean(survival))+lp[:,0].sum())
# New importance map. Keep all of the prior; use same draws across wall models.
# Nonuniform transforms in four coordinates, uniform w, uniform rank.
def replicate(seed,k):
    total=np.zeros(3)
    sample=qmc.Sobol(6,scramble=True,seed=seed).random_base2(k)
    for block in np.array_split(sample,2**(k-14)):
        u,v,x,y,w,z=block.T
        T=.005*2000**(u**1.4)
        q=10**(-3*v**2)
        t=.35+.65*x**1.7
        b=3*(1e5/3)**(y**2.5)
        jac=(1.4*u**.4)*(2*v)*(1.7*x**.7)*(2.5*y**1.5)
        j=np.floor(9*z).astype(int)
        for ii,wall in enumerate((0.,1.,w)):
            peaks=transition(j,T,t,q,b,wall,False)
            passed=(peaks[6]<=1)&(peaks[4]<.30)&(sky(np.array([25.]),peaks)[:,0]<.679**2*2.8e-9)
            total[ii]+=np.sum(jac*passed*np.exp(loglik(sky(f,peaks))))
    return total/len(sample)
if __name__=='__main__':
    print('fresh importance integrals, visible order sound envelope mixed')
    zs=[]
    for i in range(16):
        z=replicate(470032+17*i,19)
        print('seed',470032+17*i,'lnZ',np.log(z),'BF',z/fixed)
        zs.append(z)
    z=np.mean(zs,axis=0)
    err=np.std(zs,axis=0,ddof=1)/np.sqrt(len(zs))
    print('pooled lnZ',np.log(z),'SE in lnZ',err/z,'BF fixed',z/fixed,'SE BF',err/fixed,'BF free',z/free)
    assert abs(np.log(z[0])+7.044893)<3*np.hypot(.01671,err[0]/z[0])
    print('Independent numerical checks PASS')
# Additional checks on budget sensitivity and prior volume. Tensor integration
# uses a Cauchy proposal with full real support in log bin-2 energy, then
# truncation with the ORIGINAL r prior density. No stored fit files.
def dark_integral(seed,cap):
    # log q truncated at non-GW budget; exponential sample bias toward saturation
    a,b,c,d,e=qmc.Sobol(5,scramble=True,seed=seed).random_base2(18).T
    j=(e*9).astype(int)
    T=.005*2000**(a**1.4)
    t=.35+.65*b**2
    beta=3*(1e5/3)**(c**2.5)
    v=frac_over_T(j,T,t,cap)
    # transform uniform variate to distance below non-GW upper limit in decades
    u=np.expm1(6*d)/np.expm1(6)
    weight=(1.4*a**.4)*(2*b)*(2.5*c**1.5)*v*(6*np.exp(6*d)/np.expm1(6))
    p=transition(j,T,t,10**(-3+3*v*(1-u)),beta,0,True)
    accepted=(p[4]+p[5]<cap)&(p[6]<=1)&(sky(np.array([25.]),p)[:,0]<.679**2*2.8e-9)
    return np.mean(np.exp(loglik(sky(f,p)))*weight*accepted)
def stats(a):
    a=np.asarray(a)
    return np.log(a.mean(axis=0)),a.std(axis=0,ddof=1)/np.sqrt(len(a))/a.mean(axis=0)
if __name__=='__main__':
    print('dark sound lnZ at .30 and .226, SE',stats([[dark_integral(327030+i,cap) for cap in [.30,.226]] for i in range(12)]))
# Chebyshev interpolation in tilt of the cumulative radiation-era integral
# at original knots. Evaluate the final partial cell separately for each draw.
from scipy.fft import dct
knots=np.r_[1e-12,freq[freq<50],50.]
tab=trans(knots)
du=np.diff(np.log(knots))
def cumulative_table(count):
    node=2+2*np.cos(pi*(np.arange(count)+.5)/count)
    rows=[]
    for n in node:
        logP=np.log(tab)+n*np.log(knots)
        at_right=np.r_[0,np.cumsum(np.exp(logP[:-1])*du*exprel(np.diff(logP)))]/np.exp(logP)
        rows.append(at_right)
    coeff=dct(np.array(rows),type=2,axis=0)/count
    coeff[0]*=.5
    return coeff
coeff=cumulative_table(64)
def kernel_ratio(R,n):
    j=np.searchsorted(knots,R)-1
    assert min(j)>=0 and max(j)+1<len(knots)
    scale=n-2
    a=b=0.
    for row in coeff[:0:-1]:
        a,b=scale*a-b+row[j],a
    at_left=coeff[0,j]+scale*.5*a-b
    width=np.log(R/knots[j])
    step=n*width+np.log(trans(R)/tab[j])
    return np.exp(-step)*(at_left+width*exprel(step))
rr=np.geomspace(fr(.005),fr(1e9),100)
nn=np.linspace(0,4,len(rr))
def direct(end,n):
    v=np.r_[knots[knots<end],end]
    return np.sum(integrate_segments(np.log(v),np.log(trans(v)/trans(end))+n*np.log(v/end)))
error=np.max(abs(kernel_ratio(rr,nn)/np.array(list(map(direct,rr,nn)))-1))
print('Chebyshev maximum relative discrepancy on 100 test points',error)
assert error<1.e-10
limits=[np.loadtxt(raw/('UL_array_'+label+'_final.txt')).T for label in ('O3','O4a')]
def early(seed,md):
    a,b,c=qmc.Sobol(3,scramble=True,seed=seed).random_base2(18).T
    n=4*a
    T=.005*(2e11)**(b*b)
    R=fr(T)
    E=R*np.exp(5*md)
    base=2.1e-9
    def response(x):
        return base*(x/pivot)**n*trans(np.minimum(x,R))*np.minimum(R/x,1)**2*(E>=x)
    y2=response(f[1])
    width=24+np.log10(.036)
    # Handle a missing second bin separately with the actual prior.
    w=np.tan(pi*(c-.5))
    logr=np.where(y2>0,-9.10+.26*w-np.log10(np.maximum(y2,1.e-300)),width*c-24)
    jac=2*b*np.where(y2>0,pi*.26*(1+w*w)/width,1.)
    keep=(logr>=-24)&(logr<-24+width)
    r=10**logr[keep]
    n,R,E,jac=(v[keep] for v in (n,R,E,jac))
    S=np.where(R>=25,n,n-2)
    L=np.full_like(n,2.8e-9)
    for X,Z in limits: L=np.minimum(L,np.interp(S,X,Z,left=np.inf,right=np.inf))
    loss=kernel_ratio(R,n)
    if md: loss+=5*exprel(5*(n-2))
    gw=loss*response(R)*r/5.6e-6
    pt=base*r*(E/pivot)**n
    ok=(response(25.)*r<L*.679**2)&(gw<.30)
    logp=loglik(np.column_stack([response(k)*r for k in f]))
    weighted=np.exp(logp)*jac*ok
    return np.array([weighted.sum(),weighted[pt<1].sum()])/len(c)
if __name__=='__main__':
    for md in (False,True):
        z,e=stats([early(781300+i,md) for i in range(12)])
        print('MD',md,'lnZ default, capped',z,'SE',e,'surviving evidence',np.exp(z[1]-z[0]))
    print('Extra controls complete')
# Follow-up: resolve scatter in the rare capped MD integral, retaining the full
# prior. No post-selection. Oversample near the corner, then integrate only the
# known feasible r span, including its fractional prior mass in the weight.
def stretch(v,domain):
    breaks=np.array([0.,.07,.93,1.])
    index=np.searchsorted(breaks,v,side='right')-1
    return np.interp(v,breaks,domain),(np.diff(domain)/np.diff(breaks))[index]/(domain[-1]-domain[0])
def rare(seed,compare=None):
    a,b,c=qmc.Sobol(3,scramble=True,seed=seed).random_base2(18).T
    n,wn=stretch(a,[0.,.85,1.36,4.])
    lT,wT=stretch(b,[np.log10(.005),-.78,.63,9.])
    R=fr(10**lT)
    E=R*np.exp(5)
    P=2.1e-9*(E/pivot)**n
    Q=2.1e-9*(R/pivot)**n*trans(R)
    intensity=Q*(kernel_ratio(R,n)+5*exprel(5*(n-2)))
    lvk=np.where(25<=R,2.1e-9*(25/pivot)**n*trans(25.),np.where(25<=E,Q*(25/R)**(n-2),0))
    lim=np.full(len(n),2.8e-9)
    for X,Z in limits:
        lim=np.minimum(lim,np.interp(np.where(25<=R,n,n-2),X,Z,left=np.inf,right=np.inf))
    top=np.minimum.reduce([np.full(len(n),.036),1/P,5.6e-6*.30/intensity,lim*.679**2/np.maximum(lvk,1e-200)])
    span=np.maximum(0.,24+np.log10(top))
    r=10**(-24+span*(1-c**3))
    wt=wn*wT*span/(24+np.log10(.036))*3*c**2
    sky_md=np.column_stack([r*2.1e-9*(freq_i/pivot)**n*trans(np.minimum(freq_i,R))*np.minimum(R/freq_i,1)**2*(E>=freq_i) for freq_i in f])
    y=loglik(sky_md)
    if compare is not None: return compare(n,lT,r,wt,sky_md,y)
    return np.mean(np.exp(y)*wt)
if __name__=='__main__':
    vals=[rare(3166000+i) for i in range(16)]
    print('capped MD conditional r lnZ per net',np.log(vals))
    print('capped MD conditional r lnZ and SE',stats(vals),'surviving evidence',np.mean(vals)/np.exp(z[0]))
    assert abs(stats(vals)[0]+13.1452615)<.05
    print('PASS including extra controls')
