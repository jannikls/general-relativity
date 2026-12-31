# compares the certified angular records with an independent sinc-DVR eigen-solver (stdin: output of vt)
import sys,numpy as np
n=bad=0;w=1e9;nx=badx=0
cache={}
for line in sys.stdin:
    if not line.startswith('ang '):
        print(line.strip());continue
    f=line.split();J,i,m=map(int,f[1:4]);a,lo,hi=map(float,f[4:7]);LU=list(map(float,f[7:23]));nxt=float(f[23]);r=i>=800
    if (J,i) not in cache:
        # for the far-well family only the central well is certified: cut the domain at |u|<=4 when the other well is outside
        X=7.0 if not r else (7.0 if a>.55 else 1.35/max(a,.25) if a>.25 else 4.6)
        h=.045;k=int(X/h);x=h*np.arange(-k,k+1);V=(a*x*x-2*x)**2+2*J*(a*x-1) if r else (x*x-a)**2+2*J*x
        I=np.arange(len(x));D=I[:,None]-I[None,:]
        with np.errstate(divide='ignore'):T=np.where(D==0,np.pi**2/3,2*(-1.)**D/np.where(D==0,1,D)**2.0)/h**2
        cache[(J,i)]=(x,h)+np.linalg.eigh(T+np.diag(V))
    x,h,e,v=cache[(J,i)]
    n+=1;ok=lo-1e-6<=e[m]<=hi+1e-6
    if not ok:bad+=1;print('LEVEL',J,i,m,a,lo,e[m],hi)
    if m==0 and not r:
        kk=5
        if e[kk]<nxt-1e-6:bad+=1;print('NEXT',J,i,e[kk],nxt)
    for q,k in enumerate((40,120,170,199,200,230,280,360)):
        s=np.linspace((k-200)/50,(k-199)/50,5)
        ph=(np.sinc((s[:,None]-x[None,:])/h)@v[:,m])**2/h
        nx+=1
        if LU[2*q]>ph.min()+1e-8 or LU[2*q+1]<ph.max()-1e-8:badx+=1;print('AMP',J,i,m,k,LU[2*q],ph.min(),ph.max(),LU[2*q+1])
print('levels',n,'violations',bad,'| amplitudes',nx,'violations',badx)
