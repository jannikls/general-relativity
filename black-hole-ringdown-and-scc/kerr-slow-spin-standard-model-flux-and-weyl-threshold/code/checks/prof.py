# floating-point profiles F_s(xi) in translated coordinates (b,d); exploration, not a certificate
import sys,subprocess,numpy as np
J=int(sys.argv[1]); chart=sys.argv[2]; nb=int(sys.argv[3]); nd=int(sys.argv[4]); xs=[float(x) for x in sys.argv[5].split(',')]; NP=int(sys.argv[6])
EM=60. if sys.argv[2]=="tra" else 34.
def dvr(V,x,h):
    n=len(x);i=np.arange(n);D=i[:,None]-i[None,:]
    with np.errstate(divide='ignore',invalid='ignore'):T=np.where(D==0,np.pi**2/3,2*(-1.)**D/np.where(D==0,1,D)**2.0)/h**2
    return np.linalg.eigh(T+np.diag(V))
def job(a):
    # direct chart: p,t -> levels e_n, squared amplitudes at +-xi for all xi
    p,t=a;y=p**(1/3);al=(t-p*p/4)/y**2
    L=np.sqrt(max(al,0)+np.sqrt(EM/y)+3)+1.0;h=min(.16,.6*np.pi/np.sqrt(EM/y+25+max(-al,0)))
    n=int(L/h)+1;x=h*np.arange(-n,n+1)
    e,v=dvr((x*x-al)**2+2*J*x,x,h)
    k=e*y<EM;e=e[k];v=v[:,k];out=[]
    for xi in xs:
        s=np.zeros(len(e))
        for u in (y*y*xi,-y*y*xi):
            c=np.sinc((u-x)/h) if abs(u)<L else 0*x
            s+=(c@v)**2/h
        out.append(s*y)   # psi^2 = y^2 phi^2 in x variable; measure handled below
    return e*y/2,np.array(out)
def jobT(a):
    b,d,g,B=a
    # potential (d+2Bv+g v^2)^2+2J(B+gv), site v=0; well where q small
    f=lambda v:(d+2*B*v+g*v*v)**2+2*J*(B+g*v)
    c=[0.];disc=B*B-g*d
    if g>0 and disc>0:c+=[(-B+np.sqrt(disc))/g,(-B-np.sqrt(disc))/g]
    elif g>0:c+=[-B/g]
    else:c+=[-d/(2*B)]
    c=[z for z in c if abs(z)<14/np.sqrt(b)+1.2*abs(d)/b+4]
    w=lambda z:(6.5/max(np.sqrt(np.sqrt(max(disc,g*g*.1))),.5)+1.)
    lo=min(z-w(z) for z in c+[0]);hi=max(z+w(z) for z in c+[0])
    h=min(.6*np.pi/np.sqrt(EM+20+2*J*b),.16);n=int((hi-lo)/h)+1
    n0=int(np.ceil(-lo/h));x=h*(np.arange(n+1)-n0)
    V=np.minimum(f(x),4e3)
    e,v=dvr(V,x,h);k=e<EM
    return e[k]/2,v[n0,k]**2/h
def D(b,t,p):
    a=np.stack([b,t,p],1).astype('f8').tobytes()
    r=subprocess.run(['./eval%d'%J,'256',str(NP)],input=a,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if b'bad 0' not in r.stderr:sys.stderr.write(r.stderr.decode())
    return np.frombuffer(r.stdout)
def gl(a,b,n):
    x,w=np.polynomial.legendre.leggauss(n);return (a+b)/2+(b-a)/2*x,w*(b-a)/2
if __name__=='__main__':
    if chart=='dir':
        Y,W=gl(0.2,2.5,nb);T0=[gl(-7,-2,nd//5),gl(-2,2,nd-2*(nd//5)),gl(2,8,nd//5)];T=np.concatenate([z[0] for z in T0]);U=np.concatenate([z[1] for z in T0])
        par=[(y**3,t) for y in Y for t in T];wt=np.array([6*y**5*w*u for y,w in zip(Y,W) for u in U])/(4*np.pi**2)
        res=list(map(job,par))
        idx=np.concatenate([np.full(len(r[0]),i) for i,r in enumerate(res)]);be=np.concatenate([r[0] for r in res]);am=np.concatenate([r[1] for r in res],1)
        P=np.array(par);y=P[idx,0]**(1/3)
        d=D(be,P[idx,1],P[idx,0]);d=np.nan_to_num(d)
        for i,xi in enumerate(xs):
            c=wt[idx]*am[i]*y*d       # am has factor y once; total y^2
            print('dir',J,xi,'F %.8e'%c.sum(),'gain %.4e loss %.4e'%(c[c>0].sum(),c[c<0].sum()),flush=True)
    else:
        for xi in xs:
            Bq,W=gl(0.0,4.2,nb) if xi>0 else (None,None)
            par=[];wt=[]
            for b,w in zip(Bq,W):
                g=np.sqrt(b/xi);R=6+4*b+3*b**1.5
                dq,du=gl(-R,R,nd)
                for d,u in zip(dq,du):
                    t=b*b+g**4/4-g*d
                    if -7<t<9:
                        for s in (1,-1):par.append((b,d,g,s*b));wt.append(b*b*w*u/(2*np.pi**2))
            wt=np.array(wt);res=list(map(jobT,par))
            idx=np.concatenate([np.full(len(r[0]),i) for i,r in enumerate(res)]);be=np.concatenate([r[0] for r in res]);am=np.concatenate([r[1] for r in res])
            P=np.array(par);t=P[idx,0]**2+P[idx,2]**4/4-P[idx,2]*P[idx,1]
            d=np.nan_to_num(D(be,t,P[idx,2]**2));c=wt[idx]*am*d
            print('tra',J,xi,'xi3F %.8e'%c.sum(),'F %.8e'%(c.sum()/xi**3),'gain %.4e loss %.4e'%(c[c>0].sum(),c[c<0].sum()),flush=True)
