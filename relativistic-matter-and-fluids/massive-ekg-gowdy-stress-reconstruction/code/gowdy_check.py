"""A separate fixed-data nongeodesic wave test. Forward solve writes only
two stress records to the inverse. Each inverse starts with fixed wave data.
"""
import numpy as np
if not __debug__: raise RuntimeError("Enable assertions")
n=384
x=np.arange(n)*12/n
k=np.fft.rfftfreq(n,12/n)*2j*np.pi
k[-1]=0
def grad(z): return np.fft.irfft(k*np.fft.rfft(z))
def peak(z): return np.max(abs(z))
def advance(fun,t,y,h):
    a=fun(t,y)
    b=fun(t+h/2,y+h*a/2)
    d=fun(t+h/2,y+h*b/2)
    e=fun(t+h,y+h*d)
    return y+h*(a+2*(b+d)+e)/6
U0=np.array([.22*np.cos(x*np.pi/6),.15*np.sin(x*np.pi/6)])
wave0=np.vstack([U0,0*U0])
def waves(s,y,c,lt):
    P,Q,p,q=y[:4]
    ux=grad(y[:2])
    a,b=c*ux
    speed=p*p+np.exp(2*P)*q*q
    spatial=a*a+np.exp(2*P)*b*b
    force=np.array([np.exp(2*P)*(q*q-b*b),2*(a*b-p*q)])
    return np.vstack([y[2:4],c*grad(c*ux)+(lt-1/s)*y[2:4]+force]),s*(speed+spatial)/4
def solve(sign,mass):
    freq=256
    end=8*freq
    v=0*x
    for i,sg in enumerate([1,sign,1]):
        z=((x-4*i+6)%12-6)/1.8
        m=abs(z)<1
        v[m]=sg*(.53-.063*i)*np.exp(2.8*z[m]**2/(z[m]**2-1))
    y=np.vstack([wave0,0*x,v,0*x,0*x])
    def forward(t,y,record=False):
        s=1+t
        f,u,H,l=y[4:]
        c=np.exp(l)
        nn=np.exp(2*(H+l))/np.sqrt(s)
        a=c*grad(f)
        V=mass**2*nn
        kin=u*u+a*a
        pot=V*f*f
        if record:return np.array([(kin+pot)/2,(kin-pot)/(2*c*c)])
        lt=-s*pot
        z,g=waves(s,y,c,lt)
        return np.vstack([z,u,c*grad(a)+(lt-1/s)*u-V*f,s*(kin+pot)/2+g,lt])
    data=np.empty((end+1,2,n))
    resid=0
    for i in range(end+1):
        t=i/freq
        data[i]=forward(t,y,True)
        P,Q,p,q,f,u,H,l=y
        px,qx,w=grad(y[[0,1,4]])
        resid=max(resid,peak(grad(H+l)-(1+t)*(u*w+(p*px+np.exp(2*P)*q*qx)/2)))
        if i<end:y=advance(forward,t,y,1/freq)
    print('sign, mass, momentum',sign,mass,resid)
    assert resid<1e-5
    def inverse(t,z):
        s=1+t
        Y=z[-1]
        assert Y.min()>0
        Ttt,Txx=data[round(t*freq)]
        Ydot=2*s*(Y*Ttt-Txx)
        zd,g=waves(s,z,1/np.sqrt(Y),-Ydot/(2*Y))
        return np.vstack([zd,s*Ttt+g,Ydot])
    for stride in (4,2):
        z=np.vstack([wave0,0*x,1+0*x])
        for i in range(0,end,stride):z=advance(inverse,i/freq,z,stride/freq)
        err=np.array([peak(z[:4]-y[:4]),peak(z[4]-H),peak(-np.log(z[-1])/2-l)])
        print('inverse steps/time, final wave (including velocities), H, log c errors',freq//stride,err)
    assert max(err)<2e-7
    assert err[0]<7.5e-11 and max(err[1:])<1.1e-11
    return y
for mass in (1,0):
    a,b=[solve(sign,mass) for sign in (1,-1)]
    gap=peak(a[:2]-b[:2])
    if mass:
        np.savetxt("wave.csv",np.column_stack([x,*(a-b)[[0,1,-1]]]),delimiter=",",comments="",header="x,dP,dQ,dell")
        assert abs(gap-.0050132271)<1e-9 and abs(peak(a[-1]-b[-1])-.12811565)<1e-8
    print("mass, final wave position gap, log c gap",mass,gap,peak(a[-1]-b[-1]))
    assert (gap>1e-5 if mass else gap==0)
print("PASS")
