"""Reconstruct the possible pure-gauge generator of the fast eta=0 dipole."""
from raw4 import *
ctx.prec=240
n=164
data,p,s,v=load(n,1,0)
par=params(n,9,True)
for num in [0,1]:
    _,_,s,v=load(n,1,num)
    points=[];xi=[]
    for i,(x,c,A,X,w,F,Q,dQ) in enumerate(par[1]):
        H,j,K,f,g=[v[i+n*k]*x.sqrt() for k in range(5)]
        P=[Q[0]-w*F[1],Q[1]+w*F[0]]
        M=1-A+sum(q*q+X*p*p for q,p in zip(Q,P))
        V=[q-X*p for q,p in zip(Q,P)]
        W=[a+X*b*s/A for a,b in zip(V,P)]
        R=[b*K/2-a for a,b in zip([f,g],V)]
        k=int(abs(W[1])>abs(W[0]))
        xi.append(x.sqrt()*R[k]/W[k])
        points.append((H,j,K,f,g,M,A,X,Q,P,x))
    vals=jet(par,xi)
    err=np.zeros(6)
    for (H,j,K,f,g,M,A,X,Q,P,x),(u,d,e) in zip(points,vals):
        m=-(1-8*x/9)
        u,d,e=[t/x.sqrt() for t in (u,d+m*u,e+2*m*d+(m*m-2*m*(1+m))*u)]
        t=d+s*u
        eq=[K-2*u-2*d/A,H-2*(e+d-M*(d+X*t)/2)/A,j-(2*(e+s*d)+(2-M-2*(A-1))*t-M*d)/A,
            f-(Q[0]*d-X*P[0]*t)/A,g-(Q[1]*d-X*P[1]*t)/A,e+A*d-X*(e+s*d+(s+2-A)*t)]
        err=np.maximum(err,[float(abs(z)) for z in eq])
    print('dipole',num,'max errors K,H,j,f,g,trace',err)
