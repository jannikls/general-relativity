# independent check of |S_s(0)|^2: Taylor steps of the ODE along arg z = pi/4, no use of the large regular series
from mpmath import *
mp.dps=30
def amp(J,b,t,p):
    s=mpf(J)/2;m=J-1
    z0=14*exp(1j*pi/4)
    c0,c1=mpc(0),mpc(1);H=c1*z0**m;D=m*z0**(m-1) if m else mpc(0)
    for k in range(1,60):
        c=((b+1j*p*(mpf(m)/2-k+1))*c1+(m+2-k)*(m+2-k-s+1j*t)*c0)/(1j*k);c0,c1=c1,c
        H+=c*z0**(m-k);D+=(m-k)*c*z0**(m-k-1)
    z=z0;y=[H,D]
    while abs(z)>mpf("0.02"):
        h=-z*min(mpf("0.12"),mpf("0.6")/abs(z)**2);N=30
        a=[y[0],y[1]]
        for k in range(N):
            A0=1-s+1j*(t+p*z+z*z);A1=1j*(p+2*z);A2=1j;B0=b-1j*m*(z+p/2);B1=-1j*m
            r=(k+1)*k*a[k+1]+A0*(k+1)*a[k+1]+B0*a[k]
            if k>=1:r+=A1*k*a[k]+B1*a[k-1]
            if k>=2:r+=A2*(k-1)*a[k-1]
            a.append(-r/(z*(k+2)*(k+1)))
        y=[polyval(a[::-1],h),polyval([k*a[k] for k in range(len(a)-1,0,-1)],h)];z+=h
    def frob(rho):
        g=[mpc(1)]
        for k in range(1,30):
            r=(b+1j*p*(rho+k-1)-1j*m*p/2)*g[k-1]
            if k>1:r+=1j*(rho+k-2-m)*g[k-2]
            g.append(-r/((rho+k)*(rho+k-1)+(1-s+1j*t)*(rho+k)))
        v=sum(g[k]*z**k for k in range(30))*exp(rho*log(z))
        d=sum((rho+k)*g[k]*z**k for k in range(30))*exp((rho-1)*log(z))
        return v,d
    a0,a1=frob(mpf(0));b0,b1=frob(s-1j*t)
    return abs((y[0]*b1-y[1]*b0)/(a0*b1-a1*b0))**2
for J in (1,2,4):
    for b,t,p in ((1.3,.4,2.1),(-.5,-.7,1.2),(6,1.1,5),(.2,.05,.3)):
        print(J,b,t,p,nstr(amp(J,mpf(b),mpf(t),mpf(p)),16))
