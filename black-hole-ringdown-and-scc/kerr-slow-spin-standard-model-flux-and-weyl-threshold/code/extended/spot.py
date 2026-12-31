"""Hermite Galerkin sampling, independent negative-spin radial solver, no interval inference."""
import numpy as np,subprocess,itertools
from scipy.linalg import eig_banded
from scipy.special import roots_legendre
from functools import lru_cache
def rule(n,x,y):
    a,b=roots_legendre(n)
    return zip(x+(a+1)*((y-x)/2),b*((y-x)/2))
@lru_cache(None)
def basis(n,omega):
    index=np.arange(n+4)
    t=np.diag(np.sqrt(index[1:]/(2*omega)),1)
    X=t+t.T
    XX=X@X
    return np.diag(omega*(1+2*index))-omega**2*XX,np.eye(n+4),X,XX
def evaluate(n,omega,u):
    val=[(omega/np.pi)**.25*np.exp(-omega*u*u/2)]
    val.append(np.sqrt(2*omega)*u*val[0])
    for k in range(2,n):
        val.append((np.sqrt(2*omega)*u*val[-1]-np.sqrt(k-1)*val[-2])/np.sqrt(k))
    return np.stack(val,axis=-1)
def block(j,n,gamma,order):
    direct=gamma==0
    xi=np.array([0,.01,.11,.225,.375,1.05,1.65,3.55]) if direct else np.array([gamma**-2])
    args=[];coefs=[]
    for a,da in rule(order,.15 if direct else .005,2.6 if direct else 2.85):
        p=a**3 if direct else a*gamma**2
        g=np.sqrt(p)
        omega=3.0 if direct else max(1.,2*a)
        kinetic,I,X,X2=basis(n,omega)
        sites=a*a*xi if direct else 0*xi
        samples=[evaluate(n,omega,u) for u in (sites,-sites)]
        timegrid=itertools.chain(rule(order//2,-8,-2),rule(2*order,-2,2),rule(order,2,10)) if direct else rule(2*order,-7,7)
        for z,dz in timegrid:
            t=z if direct else a*a+p*p/4-g*z
            if not direct and (t>6 or t< -4):continue
            for sign in ([0] if direct else [-1,1]):
                if direct:
                    Q=X2-((t-p*p/4)/a**2)*I
                    V=2*j*X
                    measure=3*a**7*da*dz/(2*np.pi**2)  # z=t, hence d alpha = dz/y^2
                else:
                    Q=z*I+2*sign*a*X+g*X2
                    V=2*j*(sign*a*I+g*X)
                    measure=da*dz*a*a/(2*np.pi**2)
                H=(kinetic+Q@Q+V)[:n,:n]
                band=np.zeros((5,n))
                for i in range(5):band[i,:n-i]=H.diagonal(i)
                scale=a if direct else 1
                e,v=eig_banded(band,lower=True,select='v',select_range=(-100,(40 if direct else 28)/scale))
                dens=(samples[0]@v)**2
                if direct:dens+=(samples[1]@v)**2
                sel=np.max(dens,axis=0)>1e-14
                if np.any(sel):
                    args.extend((f*scale/2,t,p) for f in e[sel])
                    coefs.append(dens[:,sel]*measure)
    d=np.frombuffer(subprocess.check_output(['./spot',str(j)],input=np.array(args).tobytes()),dtype=float)
    if len(args)!=len(d) or not np.isfinite(d).all():raise RuntimeError('radial')
    print(j,n,gamma,'nodes',len(d))
    return xi,np.hstack(coefs)@d
rows=np.loadtxt('data/rows.txt',dtype=int)
for n,order in [(52,22),(76,34)]:
 for gamma in (0,.11,.525):
    values=[]
    for j in (4,2,1):
        x,z=block(j,n,gamma,order)
        values.append(z)
    for i,xi in enumerate(x):
        a=1000*(gamma or xi)
        r=next(r for r in rows if r[0]==int(bool(gamma)) and r[1]<=a<=r[2])
        g,p,w=[v[i] for v in values]
        v=np.array([g,p,w,g+p+w,g+p+3*w,g+p+5*w])
        floors=np.r_[r[3:8],r[3]+r[4]+5*r[5]]/1e6
        print('chart',r[0],'xi',xi,'components and totals in chart units',v,'min slack',min(v-floors))
        if not (v>=floors).all():raise RuntimeError('spot failure')
        if n==76 and xi==0:
            if np.max(abs(v[:3]/[.0424921,.00256709,.000874957]-1))>.04:raise RuntimeError('equator diagnostic')
print('PASS samples only')
