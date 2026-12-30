"""Non-interval collocation from 6 to 54. Python decimal, backward block elimination."""
from decimal import Decimal as D, getcontext
from functools import lru_cache
import sys, re, math
from pathlib import Path
getcontext().prec=42
n=5
zero=D(0)
one=D(1)
H=D('17.261703015132538971194092529')
P=D('9.60802278541940196763543305641')
PI2=D('9.86960440108935861883449099987615113531370')
def dot(a,b):return sum(u*v for u,v in zip(a,b))
@lru_cache(None)
def rule(d):
    # Degree n interpolant for q, collocate at all nodes except the right endpoint.
    x=[d*i/n for i in range(n+1)]
    A,B,C=[[[] for _ in x] for j in range(3)]
    for v in x:
        a=[one]
        for w in x:
            if w!=v:a=[(u-w*t)/(v-w) for u,t in zip([zero]+a,a+[zero])]
        for j,t in enumerate(x):
            A[j].append(sum(u*t**(k+1)/(k+1) for k,u in enumerate(a)))
            B[j].append(sum(u*t**(k+2)/((k+1)*(k+2)) for k,u in enumerate(a)))
            C[j].append(a[1]+sum(k*a[k]*t**(k-1) for k in range(2,n+1)))
    return x,A,B,C
def field(r,h,p,q):
    b=3+r/2;c=3-5*r/2;Dq=9*(r-2)**2/4
    f=5*(r+3)*(63+r*(27-r))/1728;g=5*r*(r+3)*(6-r)*(2*r+3)/1728
    l=(21+r)/192;m=(756-r*(312+41*r))/1536
    k=(r-6)*r*(13*r-18)/768
    T=3*h+b*p;S=2*h+c*p+Dq*q
    u=(f*p-g*q)/T;v=u-4*h+2*r*p
    N=l*p+m*q+v*S
    return N,k,2*v-S*(4+3*u/T),l+c*v+S*(2*r+(f-b*u)/T),m+Dq*v-S*g/T,T,S
def solve(a):
    for i in range(n+1):
        m=max(range(i,n+1),key=lambda j:abs(a[j][i]))
        a[m],a[i]=a[i],a[m]
        v=a[i]=[x/a[i][i] for x in a[i]]
        for j in range(n+1):
            if i!=j:
                k=a[j][i]
                a[j]=[x-k*y for x,y in zip(a[j],v)]
    return [r[-3:] for r in a]
def mesh(sub):
    for l,r,k in [(6,16,10),(16,18,100),(18,54,5)]:
        d=one/(k*sub)
        for i in range((r-l)*k*sub):yield l+i*d,d
def state(rs,Q):
    h,p=H,P;out=[]
    for (r,d),q in zip(rs,Q):
        x,A,B,C=rule(d)
        out.append((h,p))
        h,p=h+d*p+dot(B[n],q),p+dot(A[n],q)
    return out
def update(rs,Q,terminal):
    hps=state(rs,Q); blocks=[]
    a,b,c=zero,zero,terminal-Q[-1][-1]
    err=zero
    for (r,d),q,(h,p) in reversed(list(zip(rs,Q,hps))):
        x,A,B,C=rule(d)
        mat=[]
        for j in range(n):
            hh,pp=h+x[j]*p+dot(B[j],q),p+dot(A[j],q)
            N,k,u,v,w,T,S=field(r+x[j],hh,pp,q[j])
            res=N-k*dot(C[j],q)
            err=max(err,abs(res))
            mat.append([k*C[j][i]-u*B[j][i]-v*A[j][i]-(w if j==i else zero) for i in range(n+1)]+[u,v+x[j]*u,res])
        mat.append([(one if i==n else zero)-a*B[n][i]-b*A[n][i] for i in range(n+1)]+[a,b+d*a,c])
        G=solve(mat);blocks.append(G)
        a,b,c=G[0]
    dh=dp=zero
    for (r,d),q,G in zip(rs,Q,reversed(blocks)):
        x,A,B,C=rule(d)
        dq=[a*dh+b*dp+c for a,b,c in G]
        dh,dp=dh+d*dp+dot(B[n],dq),dp+dot(A[n],dq)
        for j in range(n+1):q[j]+=dq[j]
    return err
def initial(rs):
    import numpy as np
    pairs=[(6,2.24514122),(6.5,2.13262),(7,2.03404),(7.5,1.947),(8,1.86960)]
    for line in Path(__file__).with_name('fold.txt').read_text().splitlines():
        m=re.search(r'r=\s*([\d.]+).*q\+=\s*([\d.]+)',line)
        if m:pairs.append(tuple(map(float,m.groups())))
    pairs.append((54,1.568))
    x,y=zip(*pairs)
    return [[D(str(t)) for t in np.interp([float(r+s) for s in rule(d)[0]],x,y)] for r,d in rs]
def run(sub,terminal):
    rs=list(mesh(sub));Q=initial(rs)
    for it in range(18):
        err=update(rs,Q,terminal)
        print(sub,it,format(err,'.3E'),file=sys.stderr,flush=True)
        if err<D('1e-26'):break
    else: raise ArithmeticError('Newton iteration')
    print('r,h,p,q,T,S,rate,ratio')
    for (r,d),q,(h,p) in zip(rs,Q,state(rs,Q)):
        x,A,B,C=rule(d)
        for j in range(n):
            t=r+x[j];hh=h+p*x[j]+dot(B[j],q);pp=p+dot(A[j],q)
            N,k,u,v,w,T,S=field(t,hh,pp,q[j])
            if t<=50:
                assert T>0 and S>0
                print(','.join(format(t0,'.16g') for t0 in [t,hh,pp,q[j],T,S,w/k if k else D('Infinity'),hh/(PI2*t*t)]))
if __name__=='__main__':run(int(sys.argv[1]),D(sys.argv[2]))
