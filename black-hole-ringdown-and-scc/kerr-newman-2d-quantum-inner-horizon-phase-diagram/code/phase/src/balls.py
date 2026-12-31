"""Finite spectral and Gauss sums. No ball reset. Taylor and cutoff errors are separate."""
from flint import arb as R, acb as C, ctx
import sys, time

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

I=C(0,1)

def mode(a,Q,l,m,w,s,L,N): # s=-1,-2: RN axial electromagnetic-led and gravitational-led
    h=a*a+Q*Q
    d=(1-h).sqrt()
    u,v=1+d,1-d
    A,H=u*u+a*a,v*v+a*a
    q,p=w-m*a/A,w-m*a/H
    W=2*I*w
    if s<0:
        require(a==0)
        b=3+(1 if s==-2 else -1)*(9+4*h*(L-2)).sqrt()
        D=(0,h,-2,1)
        P=(-4*h,6,-2,-W)
        T=(b-6,2-L,W)
        j=1
    else:
        D=(h,-2,1,0)
        P=(2*(s-1)-2*I*(w*a*a-a*m),2*(1-s),-W,0)
        T=(s*(s-1)-L,W*(2*s-1),0)
        j=2*s-1
    def shift(M,r):
        return ((M[3]*r+M[2])*r+M[1])*r+M[0],(3*M[3]*r+2*M[2])*r+M[1],3*M[3]*r+M[2],M[3]
    def run(r,step,start=None,other=False):
        e,f,g,k=shift(D,r)
        o,t,y,z=shift(P,r)
        b0,b1,b2=shift((*T,0),r)[:3]
        rho=1-o/f if other else 0
        c,prev=start[::-1] if start else (C(1),C(0))
        pp=C(0)
        power=step if start else C(1)
        U=start[0]+step*c if start else c
        V=step*c if start else rho*c
        for n in range(int(start is not None),N):
            x=n+rho
            if start:
                res=(f*(n-1)+o)*n*c+(g*(n-2)*(n-1)+t*(n-1)+b0)*prev+(k*(n-3)*(n-2)+y*(n-2)+b1)*pp
                if s<0 and n>=3:res+=(z*(n-3)+b2)*ppp
                den=e*(n+1)*n
            else:
                res=(g*(x-1)*x+t*x+b0)*c+(k*(x-2)*(x-1)+y*(x-1)+b1)*prev
                if s<0: res+=(z*(x-2)+b2)*pp
                den=(f*x+o)*(x+1)
            ppp,pp,prev,c=pp,prev,c,-res/den
            power*=step
            tmp=power*c
            U+=tmp
            V+=(x+1)*tmp
        return U,V/step
    # Match normalised Frobenius bases at r=1
    E,F=run(u,-d)
    G,J=run(v,d)
    B,X=run(v,d,other=True)
    interior=abs((E*X-F*B)/(G*X-J*B))**2
    # Exterior vertical ray. Steps are dyadic multiples of d.
    Y=d/2
    sol=run(u,I*Y)
    while Y*w<24:
        step=Y/3 if Y*w<9 else 3/w
        F0,F1=run(u+I*Y,I*step,(C(1),C(0)))
        G0,G1=run(u+I*Y,I*step,(C(0),C(1)))
        sol=F0*sol[0]+G0*sol[1],F1*sol[0]+G1*sol[1]
        Y+=step
    r=u+I*Y
    # Substitute formal far series into D y''+P y'+T y.
    k=1 if s<0 else 0
    f=[C(1)]
    for n in range(1,37):
        res=0
        for i in range(1,min(n,3)+1):
            t0=j-n+i
            coef=0
            if k+3>=i:coef+=D[k+3-i]*t0*(t0-1)
            if k+2>=i:coef+=P[k+2-i]*t0
            if k+1>=i:coef+=T[k+1-i]
            res+=coef*f[-i]
        f.append(-res/(n*W))
    tail=0
    for term in f[::-1]:tail=tail/r+term
    exterior=abs(sol[0]/(tail*r**j))**2
    if s<0: fp,fm,fi=1/A,1/H,1
    elif s==0: fp,fm,fi=A,H,1
    elif s==1: fp,fm,fi=1/(A*q*q),1/(H*p*p),1/(w*w)
    else: fp,fm,fi=1/(4*A*q*q*(d*d+(A*q)**2)),1/(4*H*p*p*(d*d+(H*p)**2)),1/(4*w**4)
    return (p*p*fm*interior-p*q*fp/(-( -2*R.pi()*p*H/d).expm1()))/(w*fi*exterior)

def angular(l,m,c,equator):
    # Fixed point for an eigenvector with its l entry fixed to 1.
    m=abs(m)
    base=m if equator else l%2
    top=l+18
    def b(i):return (R(i*i-m*m)/(4*i*i-1)).sqrt() if i>m else R(0)
    ls=list(range(base,top+1,2));i=ls.index(l)
    diag=[k*(k+1)-c*c*(b(k)**2+b(k+1)**2) for k in ls]
    off=[-c*c*b(k+1)*b(k+2) for k in ls]+[0]
    v=[R(int(k==l)) for k in ls]+[R(0)]
    for _ in range(28):
        t=[off[j-1]*v[j-1]+off[j]*v[j+1] for j in range(len(ls))]
        lam=diag[i]+t[i]
        v=[-t[j]/(g-lam) if i!=j else R(1) for j,g in enumerate(diag)]+[R(0)]
    if equator:
        first=R(1)/2
        for k in range(1,m+1):first=first*(2*k+1)/(2*k)
        y=[first.sqrt()]
        for k in ls[1:]:y.append(-y[-1]*b(k-1)/b(k))
    else:
        y=[(R(2*k+1)/2).sqrt() for k in ls]
    return lam+c*c,sum(x*z for x,z in zip(v,y))**2/sum(x*x for x in v)

def sums(kind,Q,a,cap,nn,N,mcap=0):
    Q,a=R(Q),R(a)
    d=(1-Q*Q-a*a).sqrt();A=(1+d)**2+a*a; H=(1-d)**2+a*a
    km=d/H
    gauss=[R.legendre_p_root(nn,i,weight=True) for i in range(nn)]
    sc=kind in ['pole','eq']; eq=kind=='eq'
    ans=R(0); modes=0
    for m in range(-mcap,mcap+1):
        up=max(R(0),m*a/H)+km*(4 if not sc else 5)
        cuts=[R(0),up]
        for x in [R(z)/10 for z in (1,2,3,4,5,6,8,10,13,17,22,28,36,46,58)] + [m*a/A,m*a/H]:
            if 0<x<up:cuts.append(x)
        cuts.sort(key=float)
        part=R(0)
        for lo,hi in zip(cuts,cuts[1:]):
            if float(hi-lo)<1e-14:continue
            for z,g in gauss:
                w=(hi+lo+(hi-lo)*z)/2
                for l in range(abs(m) if sc else 1,cap+1,2 if eq else 1):
                    if sc:
                        L,wt=angular(l,m,w*a,eq) if a!=0 else (l*(l+1),R(2*l+1)/2)
                        E=mode(a,Q,l,m,w,0,L-2*m*w*a,N)
                    else:
                        wt=2*l+1
                        E=sum(mode(a,Q,l,m,w,s*(1 if kind=='df' else -1),l*(l+1),N) for s in range(1,min(2,l)+1))
                    modes+=1
                    part+=wt*E*g*(hi-lo)/2
        ans+=part
    return ans*H/(4*R.pi()**2*d**2),modes
def task(args):
    prec,kind,Q,a,cap,nn,N,mm=args
    ctx.prec=prec;ctx.threads=1
    start=time.monotonic()
    value,num=sums(kind,Q,a,cap,nn,N,mm)
    return ' '.join(map(str,args))+' count='+str(num)+' C='+value.str(19)+' acc='+str(value.rel_accuracy_bits())+' sec=%.2f'%(time.monotonic()-start)
if __name__=='__main__':
    print(task((int(sys.argv[1]),*sys.argv[2:5],*map(int,sys.argv[5:]))))
