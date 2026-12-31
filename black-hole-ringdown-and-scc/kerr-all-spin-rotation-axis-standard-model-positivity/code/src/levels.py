"""Optional sharper prefix for both azimuths. Only positive tests produce a record."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")

from flint import arb,ctx
import os,sys,numpy as np
ctx.prec=int(os.environ['BITS'])
assert ctx.prec in (256,512)
N,J=30,9
def lo(x):return x.lower()
def hi(x):return x.upper()
def down(x):return int(lo(10**8*x).floor().unique_fmpz())
def dot(x,y):return sum((a*b for a,b in zip(x,y)),arb(0))
def eig(i,S):
    sign=1 if S>0 else -1
    s=arb(abs(S))/2
    l=[s+k for k in range(N+3)]
    d=[(j+arb(1)/2)**2 for j in l]
    a=[s*s/(j*(j+1)) for j in l]
    b=[arb(0)]+[(j*j-s*s)/(j*(4*j*j-1).sqrt()) for j in l[1:]]
    L=arb(i)/100; R=arb(i+1)/100
    c=((L+R)/2).mid(); delta=max(hi(R-c),hi(c-L))
    # H=Q+1/4 at the surviving pole. Reverse m by reversing x and c.
    V=2*s*c*sign
    H={}
    for k in range(N+2):
        H[k,k]=d[k]-V*(1+a[k])+c*c*(1-a[k]**2-b[k]**2-b[k+1]**2)
        if k:H[k,k-1]=H[k-1,k]=-b[k]*(V+c*c*(a[k-1]+a[k]))
        if k>=2:H[k,k-2]=H[k-2,k]=-c*c*b[k]*b[k-1]
    M=np.zeros((N,N))
    for (j,k),v in H.items():
        if j<N and k<N:M[j,k]=float(v.mid())
    values,vec=np.linalg.eigh(M)
    drift=hi(delta*(4*s+2*R))
    spill=hi(c*c+2*s*c)
    def count(z,charge):
        f=[];g=[]
        if charge:assert d[N]-4*s*c-spill>z
        for k in range(N):
            p=H[k,k]-z-(spill if charge and k>=N-2 else 0)
            if k:
                x=H[k,k-1]
                if k>=2:
                    y=H[k,k-2]
                    p-=y*y/f[k-2]; x-=y*g[-1]
                g.append(x/f[-1])
                p-=x*g[-1]
            assert p>0 or p<0
            f.append(p)
        return sum(1 for z in f if z<0)
    lower=[];upper=[]
    for j in range(J+1):
        gap=.08*min(values[j+1]-values[j],values[j]-values[j-1] if j else 1.e8)
        x=arb(float(values[j]-gap));y=arb(float(values[j]+gap))
        if count(x,True)!=j or count(y,False)!=j+1:break
        lower.append(lo(x-drift));upper.append(hi(y+drift))
    out=[]
    for j in range(len(lower)):
        v=[arb(float(t)) for t in vec[:,j]]
        norm=dot(v,v).sqrt();v=[t/norm for t in v]+[arb(0)]*2
        w=[sum((H[k,i]*v[i] for i in range(max(0,k-2),min(N,k+3))),arb(0)) for k in range(N+2)]
        mu=dot(v,w);r=[t-mu*x for t,x in zip(w,v)]
        res=hi(dot(r,r).sqrt()+drift)
        if j+1==len(lower):
            out.append(down(lower[j]));break
        gap=lo(lower[j+1]-mu)
        if j:gap=min(gap,lo(mu-upper[j-1]))
        if not gap>res:
            out.append(down(lower[j]));break
        # Heat graph norm for H, lower shift s^2-4sc in Q (s^2 for m<0).
        tau=res/gap
        lp=max(arb(1),hi(mu+4*s*R-s*s))
        shift=lp-s*s+(4*s*R if sign>0 else 0)
        err=((1/lp+arb('0.4732')/lp**2)/2).sqrt()*(res+abs(mu+shift)*tau)
        pole=abs(dot(v,[(j+arb(1)/2).sqrt() for j in l]))
        weight=(pole+err)**2/(1-tau*tau)
        out.extend((down(max(lower[j],lo(mu-res))),-down(-weight)))
    assert len(out)%2==1
    return out
if __name__=='__main__':
    S=int(sys.argv[1])
    for i in range(600):print(i,*eig(i,S))
