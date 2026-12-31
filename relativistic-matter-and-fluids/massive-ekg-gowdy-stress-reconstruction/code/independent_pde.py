"""Independent area-time EKG test. Direct velocity, Fourier collocation, RK4.
No solver imports, no input files. Run with python3 -B -W error independent_pde.py
"""
import numpy as np
from itertools import product
import csv
if not __debug__: raise RuntimeError("Enable assertions")
np.seterr(over='raise',invalid='raise',divide='raise')
norm=lambda z:np.max(np.abs(z))
def run(n,N,steps,mu):
    print("run pulses, points, steps/time, mass:",n,N,steps,mu,flush=True)
    lab=np.arange(N)*12./N
    sig=np.array([(1,)+a for a in product((1,-1),repeat=n-1)])
    m=len(sig)
    prob=np.arange(1,m+1,dtype=float)*2/(m*(m+1))
    v=np.zeros((m,N))
    for j in range(n):
        d=((lab-12*j/n+6)%12-6)*n/5.4
        keep=abs(d)<1
        z=d[keep]**2
        v[:,keep]=sig[:,j,None]*(.530-.063*j)*np.exp(2.8*z/(z-1))
    assert norm(v*v-v[0]**2)==0 and lab[N//8]==1.5
    # m independent metrics and one common metric, 2m copies of initial fields
    gidx=np.r_[np.arange(m),np.full(m,m)]
    def source(a):
        return np.concatenate((a[:m],(np.einsum('i,ij->j',prob,a[m:]))[None,:]))
    ik=2j*np.pi*np.fft.rfftfreq(N,12/N)
    ik[-1]=0
    def grad(a): return np.fft.irfft(ik*np.fft.rfft(a))
    def split(y): return np.split(y,[2*m,4*m,5*m+1])
    y=np.zeros((6*m+2,N))
    y[2*m:4*m]=np.tile(v,(2,1))
    def rhs(s,y):
        f,u,h,l=split(y)
        c=np.exp(l)[gidx]
        M=mu**2*np.exp(2*h)/np.sqrt(s)
        q=c*grad(f)
        lt=-s*M*source(f*f)
        ht=(s*source(u*u+q*q)+lt)*.5
        acc=c*grad(q)+(lt[gidx]-1/s)*u-M[gidx]*f
        return np.vstack((u,acc,ht,lt))
    def obs(s,y):
        f,u,h,l=split(y)
        w=grad(f)
        nn=np.exp(2*h)/np.sqrt(s)
        c=np.exp(l)
        T=source(u*u+c[gidx]**2*w*w)/nn
        M=mu**2*source(f*f)
        W=(source(u*u-c[gidx]**2*w*w)/nn-M)/2
        rho=(T+M)/2
        pr=(T-M)/2
        j=c*source(u*w)/nn
        th=1/(nn*s*s)
        k=th/4
        # on-shell K in quadratic stress variables, valid also for vector KG
        K=4*((W+M/2-k)**2+k*k-j*j)+2*((pr+k)**2+(rho-k)**2)
        return th,K,s*W,h,c,nn,rho,pr,j
    def probe(t,y):
        th,K,ang,h,c,*_=obs(t+1,y)
        th,K,ang,h=[a[:,N//8] for a in (th,K,ang,h)]
        avg=prob@h[:m]
        row=dict(n=n,N=N,steps=steps,mu=mu,t=t,B=prob@th[:m]/th[m],Kratio=prob@K[:m]/K[m],
                 th_avg=prob@th[:m],th_sc=th[m],K_avg=prob@K[:m],K_sc=K[m],
                 Jensen=np.log(prob@np.exp(-2*(h[:m]-avg))),delta=avg-h[m],
                 cmin=c.min(),field_gap=norm(y[:m]-y[m:2*m]))
        assert abs(np.log(row['B'])-row['Jensen']+2*row['delta'])<1e-13
        if not mu: assert abs(row['delta'])<1e-12 and row['B']>1-1e-12
        if t==96:
            print(row)
            print("individual K, contributions",K[:m],prob*K[:m])
            spatial=obs(t+1,y)
            if (n,N,steps,mu)==(3,768,256,1):
                xth,xK=spatial[:2]
                np.savetxt("slice.csv",np.column_stack([lab,np.einsum('i,ij->j',prob,xth[:m])/xth[m],np.einsum('i,ij->j',prob,xK[:m])/xK[m],xK.T]),delimiter=",",comments="",header="x,B,Kratio,K0,K1,K2,K3,Ksc")
            for a in spatial[:2]:
                ratio=(np.einsum('i,ij->j',prob,a[:m]))/a[m]
                print("range, fraction below 1, ratio of coordinate integrals",ratio.min(),ratio.max(),(ratio<1).mean(),prob@a[:m].mean(axis=1)/a[m].mean())
        return row,ang[:m]
    dt=1/steps
    history=[]
    peaks={}
    def track(key,a):
        peaks[key]=np.maximum(peaks.get(key,np.zeros(2)),[norm(a[:m]),norm(a[m:])])
    def test(t):
        # Symmetric 6th-order time derivatives on stored full-state frames.
        s=1+t
        a,b,d,e,f,g,i=history
        yt=((i-a)-9*(g-b)+45*(f-d))/(60*dt)
        hdot,ldot=split(yt)[2:]
        def A(z):return split(z)[2]-split(z)[3]
        Att=(2*(A(a)+A(i))-27*(A(b)+A(g))+270*(A(d)+A(f))-490*A(e))/(180*dt**2)+.25/s**2
        th,K,ang,h,c,nn,rho,pr,j=obs(s,e)
        hx=grad(h)
        At=hdot-ldot-.25/s
        R=(c*grad(c*hx)-Att+ldot*At)/nn
        k=th/4
        a0=k+(hdot-.25/s)/(2*s*nn)
        b0=At/(2*s*nn)
        cross=hx*c/(2*s*nn)
        Kg=4*(R**2+k**2+2*a0**2+2*b0**2-4*cross**2)
        track('G00',k+2*b0-rho)
        track('G11',2*a0-k-pr)
        track('G22',R+a0-b0-ang/s)
        track('geomK_abs',Kg-K)
        track('KG_acc',split(yt-rhs(s,e))[1])
        if t==96:
            p=Kg[:,N//8]
            print("metric K ratio / abs K gap at probe",prob@p[:m]/p[m],norm(p-K[:,N//8]))
            assert abs(prob@p[:m]/p[m]-prob@K[:m,N//8]/K[m,N//8])<(2e-4 if N==384 else 2e-5)*max(1,abs(prob@p[:m]/p[m]))
    rows=[]; angular=[]
    for step in range(96*steps+4):
        t=step*dt
        s=1+t
        if step<=96*steps:
            f,u,h,l=split(y)
            track("hx-J",grad(h)-s*source(u*grad(f)))
            if step%(12*steps)==0:
                row,a=probe(t,y)
                rows.append(row);angular.append(a)
        if abs(step-round(t)*steps)<=3:
            history.append(y)
            history=history[-7:]
            if len(history)==7 and step%steps==3: test(round(t))
        if step==96*steps+3:break
        d1=rhs(s,y)
        d2=rhs(s+dt/2,y+dt*d1/2)
        d3=rhs(s+dt/2,y+dt*d2/2)
        d4=rhs(s+dt,y+dt*d3)
        y=y+(dt/6)*(d1+d4+2*(d2+d3))
    print("maxima (individual, common)",peaks,flush=True)
    assert max(peaks['hx-J'])<1e-5 and max(peaks['G22'])<1e-5
    return rows,np.array(angular),prob
def inverse(coarse,fine,p):
    d=len(p)-1
    matrix=lambda y:y[:,:-1]-y[:,[-1]]
    X=matrix(fine[-d:])
    C=matrix(coarse[-d:])
    sv=np.linalg.svd(X,compute_uv=False)
    print("fine contrast matrix",X,"singular values",sv,"cond",sv[0]/sv[-1],"change",np.linalg.norm(X-C,2))
    print("max absolute row sum (all weights, unit componentwise noise)",norm(np.abs(np.einsum('ij,jk->ik',np.vstack([np.eye(d),-np.ones(d)]),np.linalg.inv(X))).sum(axis=1)))
    for true in [p,p[::-1]]:
        target=np.einsum('ij,j->i',fine,true)
        x=np.linalg.solve(C,target[-d:]-coarse[-d:,-1])
        fit=np.r_[x,1-x.sum()]
        print("true, fit, peak weight error, held-out t=12..%d residual"%(96-d*12),true,fit,norm(fit-true),norm((np.einsum('ij,j->i',coarse,fit)-target)[1:-d]))
        assert norm(fit-true)<1e-4
    print("window ends, sigma_min, cond",[(12*i,np.linalg.svd(matrix(fine[i-d+1:i+1]),compute_uv=False)[-1],np.linalg.cond(matrix(fine[i-d+1:i+1]))) for i in range(d,9)])
    assert sv[-1]>.005
if __name__=="__main__":
    np.set_printoptions(precision=12)
    allrows=[]
    for n in (3,2):
        designs=[(384,64,1),(384,128,1),(768,128,1),(384,128,0)]
        result=[]
        for N,steps,mu in designs:
            r=run(n,N,steps,mu)
            result.append(r)
            allrows.extend(r[0])
            with open('independent.csv','w',newline='') as fp:
                w=csv.DictWriter(fp,fieldnames=allrows[0])
                w.writeheader();w.writerows(allrows)
        a,b,c,z=result
        for key in ['B','Kratio']:
            print("final time, space differences",key,*(abs(i[0][-1][key]-j[0][-1][key]) for i,j in [(a,b),(b,c)]))
        inverse(b[1],c[1],c[2])
        if n==3:
            assert abs(c[0][-1]['B']-.98775203)<1e-6 and abs(c[0][-1]['Kratio']-3.39659)<2e-5
            assert c[0][2]['B']>1.003 and z[0][-1]['B']>1.52
    print("PASS")
