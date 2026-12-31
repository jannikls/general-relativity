"""Numerical audit of the stated synthetic Fisher experiment. Analytic gradients, QR."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import numpy as np
from scipy.special import roots_legendre
pi=np.pi
def psd(band,f):
    if band=='LVK':
        x=f/215
        return 1e-49*(x**(-4.14)-5/x**2+111*(1-x**2+x**4/2)/(1+x**2/2))
    if band=='ET':
        x=f/100
        return 1e-50*(2.39e-27*x**(-15.64)+0.349*x**(-2.145)+1.76*x**(-0.12)+1.10*x**1.1)**2
    z=f/.01909
    P=2.25e-22*(1+(.002/f)**4)
    A=9e-30*(1+(.0004/f)**2)*(1+(f/.008)**4)
    return 10/(3*(2.5e9)**2)*(P+2*(1+np.cos(z)**2)*A/(2*pi*f)**4)*(1+.6*z*z)
def fisher(band,m1,m2,snr,N):
    x,w=roots_legendre(N)
    M=(m1+m2)*4.925491e-6
    eta=.9999*m1*m2/(m1+m2)**2
    fl={'LVK':20,'LISA':1e-4,'ET':3}[band]
    fh=6**(-1.5)/pi/M
    f=fl*(fh/fl)**((x+1)/2)
    weight=w*f**(-4/3)/psd(band,f)
    weight/=weight.sum()
    v=(pi*M*f)**(1/3)
    A=3/(128*eta)
    a2=20/9*(743/336+11*eta/4)
    a3=-16*pi
    a4=10*(3058673/1016064+5429*eta/1008+617*eta**2/144)
    a5=pi*(38645/756-65*eta/9)
    l=1+3*np.log(v)
    F=v**-5+a2*v**-3+a3*v**-2+a4/v+a5*l
    D=(-5*v**-5-3*a2*v**-3-2*a3*v**-2-a4/v+3*a5)/3
    d_eta=eta*(55/9*v**-3+10*(5429/1008+617*eta/72)/v-pi*65/9*l)-F-.6*D
    cols=np.array([A*D,A*d_eta,A*4*v**-2,-10*A/v,A*l,2*pi*f*M,np.ones_like(f),A*v**5]).T
    prior=np.diag([0,1,12/113,.2,1/30,0,0,0])
    B=np.vstack([cols*(snr*np.sqrt(weight))[:,None],prior])
    return np.array([1/np.linalg.norm(B[:,-1]),1/abs(np.linalg.qr(B,mode='r')[-1,-1])])
def signal(sig,k,X):
    s=-(60763/84+44*X)*X**4*sig**2
    t=-6*X**4*(4+33*(1-X))*2*k/3
    return s,t
M=7+np.sqrt(56)
exact=(1600*np.sqrt(39)/25**4,-43808/25**5)
edge=(96/(7*M*M),-8*(1+5*M+50*M*M/7)/M**5)
print('assumed Lambda20=0. Columns: fixed, marginalized, exact S2^2, tide, edge S2^2, tide')
for trial in [('LVK',34,32,80),('LVK',20,6,36),('ET',30,30,1000),('ET',30,3,500),
              ('LISA',1e6,1e6,3000),('LISA',1e6,1e5,1000)]:
    lo,hi=[fisher(*trial,n) for n in (256,512)]
    assert np.max(abs(lo/hi-1))<2e-6
    X=trial[1]/(trial[1]+trial[2])
    s,t=signal(*exact,X);u,v=signal(*edge,X)
    assert 0<t<-s and 0<v<-u and -u<hi[1]
    print(trial,*['%.7g'%x for x in (*hi,s,t,u,v)])
print('EMRI simple divisions',exact[0]/.018,edge[0]/.018)
print('forecast PASS')
