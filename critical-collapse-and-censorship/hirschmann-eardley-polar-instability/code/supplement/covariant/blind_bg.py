"""Center-normalized polar time. F rotates by +w*tau. D=z d/dz."""
import numpy as np
from scipy.integrate import solve_ivp
def initial(z):
    w=1.9154446
    def rhs(x,v):
        A,b,f,q=v; u=A.real-1; p=q+1j*w*f; X=(x/b.real)**2
        return np.array([A*(-u+abs(q)**2+X*abs(p)**2),b*u,q,
            (X*((1+1j*w-u)*p+1j*w*q)-(1+u)*q)/(1-X)])/x
    sol=solve_ivp(rhs,[1e-8,5.003536],[1,1,np.sqrt(4*np.pi)*.67217263/w+0j,0],rtol=3e-12,atol=1e-14,dense_output=True)
    A,b,f,q=sol.sol(np.clip(z,1e-8,5.003536))
    return A.real,b.real,f,q
if __name__=='__main__':
    z=np.r_[0,.05,.1,.2,.3,.5,.75,1,1.5,2,3,4,5,5.003538]
    print(np.array([z,*initial(z)]).T)

from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.threads=8

def grid(n,c=12,hp=False):
    # Right Chebyshev Radau on [0,1] with 0 adjoined for the background only
    if hp:
        x=[(arb(i*2)/(2*n-1)).cos_pi()/2+arb(1)/2 for i in range(n)]+[arb(0)]
    else:
        x=list(.5+.5*np.cos(2*np.pi*np.arange(n)/(2*n-1)))+[0.]
    y=[v/(c-(c-1)*v) for v in x]
    def mats(t):
        wt=[]
        for i,v in enumerate(t):
            w=1
            for j,u in enumerate(t):
                if i!=j:w*=v-u
            wt.append(1/w)
        d=[];dd=[]
        for i,v in enumerate(t):
            row=[wt[j]/wt[i]/(v-u) if i!=j else 0 for j,u in enumerate(t)]
            row[i]=-sum(row)
            row2=[2*h*(row[i]-1/(v-u)) if i!=j else 0 for j,(u,h) in enumerate(zip(t,row))]
            row2[i]=-sum(row2)
            a=2*v*(1-(c-1)*v/c)
            d.append([a*h for h in row])
            dd.append([a*(a*k+(2-4*(c-1)*v/c)*h) for k,h in zip(row2,row)])
        return (arb_mat(d),arb_mat(dd)) if hp else (np.array(d),np.array(dd))
    return x,y,mats(x),mats(x[:-1])

def bg_matrix(data,pars,hp,jac=True):
    x,y,(D,E),_=data
    n=len(x)
    w=pars[-1]
    M=arb_mat if hp else np.array
    A,b,F,G=[pars[i*n:(i+1)*n] for i in range(4)]
    def apply(m):
        v=m*M([[a,h,f,g] for a,h,f,g in zip(A,b,F,G)]) if hp else np.einsum('ij,kj->ik',m,np.array([A,b,F,G]))
        return [[v[i,j] for i in range(n)] for j in range(4)]
    DA,Db,q,h=apply(D)
    _,_,dq,dh=apply(E)
    rows=[]; res=[]
    def add(r,blocks,rw=0):
        res.append([r])
        if not jac:return
        line=[]
        for a,d,e in blocks:
            line.extend([(a if i==j else 0)+(d*D[i,j] if d else 0)+(e*E[i,j] if e else 0) for j in range(n)])
        rows.append(line+[rw])
    O=(0,0,0)
    for i in range(n):
        a,u,B,f,g,l,m=A[i],A[i]-1,b[i],F[i],G[i],q[i],h[i]
        p=l-w*g; r=m+w*f
        X=y[i]/B**2
        V=-u+l*l+m*m+X*(p*p+r*r)
        add(DA[i]-a*V,[(a-V,1,0),(2*a*X*(p*p+r*r)/B,0,0),(-2*a*X*r*w,-2*a*(l+X*p),0),(2*a*X*p*w,-2*a*(m+X*r),0)],2*a*X*(p*g-r*f))
        if i==n-1:
            for j,val in [(n,b[0]-1),(3*n-1+ n,G[-1])]:
                res.append([val])
                if jac: rows.append([int(k==j) for k in range(4*n+1)])
            weights=[]
            for j,v in enumerate(x):
                bprod=1
                for l0,var in enumerate(x):
                    if j!=l0:bprod*=v-var
                weights.append(1/bprod)
            dx=[-t/weights[-1]/v for t,v in zip(weights[:-1],x[:-1])]
            dx.append(-sum(dx))
            Y=y[0]*0+1/(((x[1]/y[1]-x[1])/(1-x[1])))/B**2
            for sign,ff,gg,idx,other in [(1,f,g,2,3),(-1,g,f,3,2)]:
                V=w*w*ff+sign*w*gg
                res.append([6*sum(v*t for v,t in zip(dx,[F,G][idx-2]))+Y*V])
                if jac:
                    row=[0]*(4*n+1)
                    row[idx*n:(idx+1)*n]=[6*v for v in dx]
                    row[(idx+1)*n-1]+=Y*w*w
                    row[(other+1)*n-1]+=sign*Y*w
                    row[2*n-1]=-2*Y*V/B
                    row[-1]=Y*(2*w*ff+sign*gg)
                    rows.append(row)
            continue
        add(Db[i]-B*u,[(-B,0,0),(-u,1,0),O,O])
        for sign,t,z,dt,pp,rr,ff,gg in [(1,l,m,dq[i],p,r,f,g),(-1,m,l,dh[i],r,p,g,f)]:
            W=dt-sign*w*z+(1-u)*pp-sign*w*rr
            diag=(X*w*w,1+u-X*(1-u),1-X)
            off=(sign*X*w*(1-u),sign*2*X*w,0)
            add(dt+(1+u)*t-X*W,[(t+X*pp,0,0),(2*X*W/B,0,0)]+([diag,off] if sign==1 else [off,diag]),X*(sign*(2*z+(1-u)*gg)+2*w*ff))
    return (M(rows) if jac else None),M(res)

def solve(n,c=12,hp=False,it=5):
    grid0=grid(n,c,False)
    A,b,f,q=initial(np.sqrt(np.array(grid0[1]))*5.003538)
    pars=list(np.r_[A,b/5.003538,f.real,f.imag,1.9154446])
    data=grid(n,c,True) if hp else grid0
    if hp:pars=list(map(arb,pars))
    for k in range(it):
        J,R=bg_matrix(data,pars,hp)
        d=J.solve(R).entries() if hp else np.linalg.solve(J,R).ravel()
        pars=[(a-b).mid() if hp else a-b for a,b in zip(pars,d)]
        if hp: print('bg',n,k,max(float(abs(v)) for v in d),flush=True)
    return data,pars
