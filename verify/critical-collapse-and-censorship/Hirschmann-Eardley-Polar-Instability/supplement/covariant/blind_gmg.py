"""GMG invariant block in the polar-areal background frame.
A jet is (value, D value, D^2 value). F is a pair of real scalars.
Rows have local coefficients in the basis (1,D,D^2) for each field.
"""
from blind_bg import *
def local(s,ell,x,c,A,X,w,F,Q,dQ):
    U=A-1; L=ell*(ell+1)
    P=[Q[0]-w*F[1],Q[1]+w*F[0]]
    dP=[dQ[0]-w*Q[1],dQ[1]+w*Q[0]]
    M=-U+sum(q*q+X*p*p for q,p in zip(Q,P))
    N=M+2*U
    a=1-(c-1)*x/c
    def basis(j,i,power):
        v,d,e=[int(j==3*i+k) for k in range(3)]
        m=power*a
        return v,d+m*v,e+2*m*d+(m*m-2*m*(1-a))*v
    def col(j):
        if ell:
            H,dH,_=basis(j,0,ell)
            J,dJ,_=basis(j,1,ell)
            K,dK,ddK=basis(j,2,ell)
            eq=[dJ+(1-U+N)*J-dH-(s+M)*H-dK-s*K,
                dH+N*H-X*(dJ+(s+1-U+M)*J)-dK,
                ddK+(3+U)*dK+(2+2*U-L*A)*K-2*(dH+(1+U)*H)
                 -X*(ddK+(2*s+1-U)*dK+s*(s+1-U)*K-2*(dJ+(s+1-U)*J))]
            C,dC=K-H,dK-dH
            B,dB=K+H,dK+dH
        else:
            h,dh,_=basis(j,0,2); k,dk,_=basis(j,1,2)
            h*=x;dh*=x;k*=x;dk*=x
            eq=[dh+A*h+2*X*k*sum(p*p for p in P),dk-A*h]
            B,dB=-k,-dk
            C,dC=k,dk
            J=dJ=0
        fields=[basis(j,len(eq)+i,ell) for i in range(2)]
        S=[]; R=[]
        for i,(f,d,e) in enumerate(fields):
            sign=2*i-1
            g,dg,_=fields[1-i]
            t=d+s*f+sign*w*g
            dt=e+s*d+sign*w*dg
            if ell:
                eq[0]-=4*P[i]*f
                eq[1]-=4*Q[i]*f
            else:
                eq[0]-=2*(Q[i]*d+X*P[i]*t)
            S.append((t+B*P[i]-J*Q[i],dt+dB*P[i]+B*dP[i]-dJ*Q[i]-J*dQ[i]))
            R.append((d+C*Q[i]+X*J*P[i],e+dC*Q[i]+C*dQ[i]+X*((dJ+(2-2*U)*J)*P[i]+J*dP[i])))
        for i,(r,dr) in enumerate(R):
            t,dt=S[i]
            eq.append(dr+(1+U)*r-X*(dt+(s+1-U)*t+(2*i-1)*w*S[1-i][0])-L*A*fields[i][0])
        return eq
    return list(zip(*(col(j) for j in range(3*(5 if ell else 4)))))

def params(n,c,hp=False,box=None):
    if hp:
        data=grid(n,c,True)
        pars=box if box is not None else [arb(l.strip()) for l in open(f'fixed{n}_{c}.dat')]
    else:
        data,pars=solve(n,c)
    x,y,(D,E),op=data
    A,b,F,G=[pars[i*(n+1):(i+1)*(n+1)] for i in range(4)]
    v=arb_mat(list(zip(F,G))) if hp else np.array([F,G]).T
    q=D*v if hp else np.einsum('ij,jk->ik',D,v)
    dq=E*v if hp else np.einsum('ij,jk->ik',E,v)
    return op,[(x[i],c,A[i],y[i]/b[i]**2,pars[-1],[F[i],G[i]],[q[i,0],q[i,1]],[dq[i,0],dq[i,1]]) for i in range(n)]

def matrix(par,s,ell,hp=False):
    (D,E),args=par
    n=len(args); m=5 if ell else 4
    if not hp:
        coef=np.array([local(s,ell,*a) for a in args]).reshape(n,m,m,3)
        return np.einsum('iabk,kij->aibj',coef,np.stack([np.eye(n),D,E])).reshape(m*n,m*n)
    mat=acb_mat(m*n,m*n)
    for i,arg in enumerate(args):
        for a,row in enumerate(local(s,ell,*arg)):
            for b in range(m):
                v,d,e=row[b*3:b*3+3]
                if d or e:
                    for j in range(n):
                        mat[a*n+i,b*n+j]=d*D[i,j]+e*E[i,j]+(v if j==i else 0)
                elif v:mat[a*n+i,b*n+i]=v
    return mat
