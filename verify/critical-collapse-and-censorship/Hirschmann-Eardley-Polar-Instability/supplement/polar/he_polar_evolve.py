"""Characteristic method of lines in outgoing similarity time."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['VECLIB_MAXIMUM_THREADS']='1'
import numpy as np
from scipy.linalg import solve, eigvals
from pathlib import Path
__author__='Jannik Schilling'
omega=float(Path('background_root.txt').read_text().split()[0])
def background(x):
    lines=Path('../axial/he/css_profile.txt').read_text().splitlines()
    out=np.full((6,len(x)),np.nan)
    for i in range(0,len(lines),1267):
        a,h=map(float,lines[i].split()[1:3])
        co=np.array([float('0' if l.startswith('[+/-') else l.strip('[').split()[0]) for l in lines[i+1:i+1267]]).reshape(6,-1)
        t=(x-a)/h
        j=(t>=0)&(t<=1)
        s=np.polynomial.polynomial.polyval(t[j],co.T)
        if a==1:s[1]=1+(x[j]-1)*s[1]
        out[:4,j]=s[:4]
        out[4:,j]=np.polynomial.polynomial.polyval(t[j],np.polynomial.polynomial.polyder(co[2:4].T))/h
    if not np.isfinite(out).all():raise ValueError('grid')
    return out
def grid(n):
    k=np.arange(n)
    t=np.cos(np.pi*k/(n-.5))
    x=(1+t)/2
    w=(-1.)**k*np.cos(np.pi*k/(2*n-1))
    w[0]*=.5
    D=w[None,:]/w[:,None]/(x[:,None]-x[None,:]+np.eye(n))
    D-=np.diag(D.sum(1))
    return x,D
def system(l,n):
    x,dx=grid(n)
    A,b,v,h,dv,dh=background(x)
    k=1+x/b
    y=2*x/(x+b)
    a,c=x*v,x*h
    da=k*(a+x*x*dv)+(k-1)*omega*c
    dc=k*(c+x*x*dh)-(k-1)*omega*a
    L=l*(l+1)
    E=np.eye(n)
    D=k[:,None]*(x[:,None]*dx+l*E)
    R=np.diag((k-1)*omega)
    S=np.block([[D,R],[-R,D]])
    size=(2+(l>1))*n
    state=np.eye(size)
    P=state[:2*n]
    Q=S@P
    p,q=np.split(P,2)
    m,o=np.split(Q,2)
    C=state[2*n:] if l>1 else np.zeros_like(p)
    N=D@C
    A,y,a,c,da,dc,xcol=[i[:,None] for i in (A,y,a,c,da,dc,x)]
    H=solve(D,2*(a*m+c*o))
    U=solve(D+2*E,-(L-2)/2*N-D@H+2*H-4*(a*p+c*q))
    j=int(l==1)
    B=xcol**j*solve(D+np.diag(j*k-1+(a*a+c*c).ravel()),U/xcol**j)
    F=solve(D+A*E,A*((1+L/2)*H+L*(L-2)/4*C+L/2*(U+4*B)))
    dF=D@F
    src=np.vstack([L*A*(w+B*v)-dF*v-F*(z+A*v) for w,v,z in ((p,a,da),(q,c,dc))])
    Y=np.tile(y,(2,1))
    dt=solve(S+np.eye(2*n),((1-Y)*(S@Q)+(np.tile(A,(2,1))-Y)*Q-src)/Y)
    dt+=omega*np.vstack([-q,p])
    if l>1:
        ct=solve(D+E,((1-y)*(D@N)+(A-y)*N+2*A*(U+2*B+H))/y)
        dt=np.vstack([dt,ct])
    return x,dt
def propagate(M,dt):
    # Subdiagonal [4/5] Pade, applied as solves at its poles.
    from math import factorial as fac
    def coeff(i,j):
        return [fac(i+j-h)*fac(i)/(fac(i+j)*fac(i-h)*fac(h)) for h in range(i+1)]
    roots=lambda i,j:np.polynomial.polynomial.polyroots(coeff(i,j))
    poles=-roots(5,4); zeros=roots(4,5)
    E=np.eye(len(M)); R=E.copy()
    for i,t in enumerate(poles):
        if i<len(zeros):R=R-dt/zeros[i]*(M@R)
        R=solve(E-dt/t*M,R)
    return R.real
def pencil(samples,dt,rank):
    # Delay coordinates, with rank fixed by the number of fitted pairs.
    p=np.lib.stride_tricks.sliding_window_view(samples,round(3/dt))
    u,s,v=np.linalg.svd(p[:-1],full_matrices=False)
    m=(u[:,:rank].T@p[1:]@v[:rank].T)/s[:rank]
    return sorted([i for i in np.log(eigvals(m))/dt if i.imag>0],key=lambda t:-t.real)
def experiment(l,n,dt,alternate=False,viscosity=8,order=10):
    x,M=system(l,n)
    k=np.arange(n)
    T=np.cos(np.outer(k,k)*np.pi/(n-.5))
    visc=viscosity*n*(k/n)**order
    M-=np.kron(np.eye(len(M)//n),(T*visc)@np.linalg.inv(T))
    if not np.isfinite(M).all():raise ArithmeticError('matrix')
    z=eigvals(M)
    z=sorted(z[z.imag>=0],key=lambda t:-t.real)
    def pulse(c,w):
        t=1-((x-c)/w)**2
        y=np.zeros_like(t)
        y[t>0]=np.exp(1-1/t[t>0])
        return y
    u=np.concatenate([pulse(.38,.28),-.65*pulse(.48,.35),.46*pulse(.29,.25)])[:len(M)]
    if alternate:
        u=np.concatenate([-.84*pulse(.57,.34),pulse(.35,.25),-.32*pulse(.42,.28)])
    P=propagate(M,dt)
    if not np.isfinite(P).all():raise ArithmeticError('propagator')
    data=[]
    for j in range(round((22 if l==1 else 48)/dt)+1):
        data.append(u[0])
        u=P@u
    data=np.array(data)
    if not np.isfinite(data).all():raise ArithmeticError('evolution')
    fit=pencil(data[round((9 if l==1 else 28)/dt):],dt,4)
    fmt=lambda seq:' '.join('%.8f%+.8fi'%(v.real,v.imag) for v in seq)
    print(l,n,dt,'signal',fmt(fit),'operator',fmt(z[:3]),'growing pairs',sum(t.real>0 for t in z),flush=True)
    return data,fit
if __name__=='__main__':
    with np.errstate(all='ignore'):
        for l in [2,3,1]:
            for n,dt in {2:[(80,.08),(96,.05),(112,.04),(128,.025)],1:[(80,.08),(96,.05),(112,.04),(128,.025)],3:[(120,.08),(132,.05),(144,.04),(156,.025)]}[l]:
                data,fit=experiment(l,n,dt)
                if l==2:
                    if n==128:
                        np.savetxt('.build/wave.dat',np.c_[dt*np.arange(len(data)),data],fmt='%.13g')
                    if n==80:coarse=fit[0]
                    if n==128:fine=fit[0]
        print('Second compact pulse family')
        data,fit=experiment(2,128,.025,True)
        print('Quadrupole grid tests at fixed time step 0.04')
        for n in (80,96,128):experiment(2,n,.04)
        print('Alternate spectral viscosity 12 N (k/N)^12')
        for n in (112,128):experiment(2,n,.04,viscosity=12,order=12)
        # Comparison only after solving. No rate enters the time step or the fit.
        ref=complex(*map(float,Path('growth.seed').read_text().split()))
        if max(abs(fit[0]-ref),abs(fine-ref))>5e-6 or abs(fine-ref)>abs(coarse-ref):
            raise ArithmeticError('quadrupole comparison requires review')
