"""Generate candidates only. Approximate linear solves, no error claims."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['VECLIB_MAXIMUM_THREADS']='1'
import numpy as np
from flint import arb as A, arb_mat as Mat, ctx
from scipy.linalg import lu_factor,lu_solve
ctx.prec=150
def floats(a): return np.array([[float(x.mid()) for x in row] for row in a.tolist()])
def save(name,params,values):
    with open('inputs/'+name+'.in','w') as f:
        print(*params,file=f)
        for row in values:print(' '.join(A(v).mid().str(39,radius=False) for v in row),file=f)
def leg(x,n):
    p=[A(1),x]
    for j in range(2,n+1): p.append(((2*j-1)*x*p[-1]-(j-1)*p[-2])/j)
    return p[:n+1]
def angular(n,l):
    xs=[A.legendre_p_root(2*n,k,weight=True) for k in range(n)]
    t=Mat([leg(x,2*l)[::2] for x,w in xs])
    return xs,t,Mat([[w*t[i,j]*(4*j+1) for j in range(l+1)] for i,(x,w) in enumerate(xs)])
def extreme(l):
    xs,t,p=angular(2*l+2,l); C=[A(5)/4]+[A(0)]*l
    for _ in range(16):
        res=[];jac=[]
        for i,(x,w) in enumerate(xs):
            f=sum(C[j]*t[i,j] for j in range(l+1))
            s=A(9)/4*(1-x*x)/f**7
            d=[-t[i,j]*(2*j*(2*j+1)+A(1)/4) for j in range(l+1)]
            res.append([s+sum(a*b for a,b in zip(C,d))])
            jac.append([v-7*s/f*t[i,j] for j,v in enumerate(d)])
        r=p.transpose()*Mat(res)
        z=(p.transpose()*Mat(jac)).solve(r)
        C=[(v-z[i,0]).mid() for i,v in enumerate(C)]
    save('extreme',[l],[C])
def rt(l,e,n=48):
    xs=[A.legendre_p_root(n+1,k,weight=True)[0] for k in range(n+1)]
    T=[leg(x,n) for x in xs]; c=[A(0)]*(n+1)
    # q=log(rho/2)-2c_normalizer
    for _ in range(12):
        r=[]; jac=[]
        for p in T:
            s=(2*A(e)*p[l]/10-sum(x*y for x,y in zip(p,c))).exp()
            r.append([s-1-l*(l+1)*A(e)*p[l]/10-sum(k*(k+1)*x*y for k,(x,y) in enumerate(zip(p,c)))])
            jac.append([-(s+k*(k+1))*v for k,v in enumerate(p)])
        z=Mat(jac).solve(Mat(r)); c=[(v-z[k,0]).mid() for k,v in enumerate(c)]
    save('rt%d%d'%(l,e),[l,e,n],[c])
def radial(s,N):
    D=1-s*s
    # T_2j(s)
    t=[A(1),2*s*s-1];dt=[A(0),4*s]
    for j in range(2,N):
        t.append((2*t[1]*t[-1]-t[-2]).mid())
        dt.append((8*s*t[-2]+2*t[1]*dt[-1]-dt[-2]).mid())
    return D,[D*D*v for v in t],[(8*s*s-4*D-4*j*j*D)*v-7*D*s*dt[j] for j,v in enumerate(t)],t

def finite(label,N,L):
    J=A(label)
    n=2*L+4; xs,t,p=angular(n,L); tt=t.transpose()
    r=[radial((A(2*i+1)/(4*N)).cos_pi(),N) for i in range(N)]
    B=Mat([z[1] for z in r]); BB=Mat([z[2] for z in r]); T=Mat([z[3] for z in r])
    B0=Mat([[z[0]]+z[1][:-1] for z in r]); BB0=Mat([[-2]+z[2][:-1] for z in r])
    one=Mat([[1]*n]*N)
    S=Mat([[A(9)*J**2/16*(1-x*x)*z[0]**2 for x,w in xs] for z in r])
    b,b0,bb,bb0,t0,s,tf,pf=map(floats,[B,B0,BB,BB0,T,S,t,p])
    ll=-4*(2*np.arange(L+1))*(2*np.arange(L+1)+1)
    def mats(pot):
        return [lu_factor((bb0-pot[:,None]*b0) if not j else (bb+ll[j]*t0-pot[:,None]*b)) for j in range(L+1)]
    def apply(mats,r):
        return np.array([lu_solve(m,r[:,k]) for k,m in enumerate(mats)]).T
    c=np.zeros((N,L+1)); c[0,0]=.2*J**.5
    for i in range(70):
        y=b@c; y[:,0]=b0@c[:,0]; f=1+y@tf.T
        pot=7*(s*f**-8)@pf[:,0]
        M=mats(pot)
        new=apply(M,(-s*f**-7-pot[:,None]*(f-1))@pf)
        d=np.max(abs(c-new)); c=new
        if d<1.e-9:break
    print('float',J,i,d,c[0,0],f.min(),f.max(),flush=True)
    C=Mat(c.tolist())
    for i in range(45):
        V=B*C; H=BB*C; Z=T*C
        C0=Mat([[C[j,0]] for j in range(N)]); V0=B0*C0; H0=BB0*C0
        for j in range(N):
            V[j,0]=V0[j,0]; H[j,0]=H0[j,0]
            for k in range(1,L+1): H[j,k]+=int(ll[k])*Z[j,k]
        F=one+V*tt
        R=H+Mat([[S[j,k]/F[j,k]**7 for k in range(n)] for j in range(N)])*p
        d=apply(M,floats(R)); C=(C-Mat(d.tolist())).mid()
        if np.max(abs(d))<1.e-33:break
    print('corrected',i,np.max(abs(d)),(1+4*C[0,0]).str(23),'tails',np.max(abs(floats(C)[-1])),np.max(abs(floats(C)[:,-1])),flush=True)
    save('j'+label,[label,N,L],C.tolist())
if __name__=='__main__':
    if len(sys.argv)>1:finite(sys.argv[1],*map(int,sys.argv[2:]))
    else:
        extreme(32)
        for l,e in [(2,1),(2,3),(3,3)]:rt(l,e)
