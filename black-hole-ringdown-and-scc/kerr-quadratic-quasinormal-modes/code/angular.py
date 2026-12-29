"""Infinite pentadiagonal eigenpairs and the angular complement."""
from flint import acb as C, arb as R, acb_mat as Mat, acb_poly as Poly, ctx
from math import factorial
from functools import lru_cache

def check(ok, *msg):
    if not ok: raise ArithmeticError(*msg)

def plus(t): return R(t).upper()
def mag(z): return abs(z).upper()
def pad(z,t): return z+C(R(0,plus(t)),R(0,plus(t)))

def xcoef(l,m):
    return R(2*m)/(l*(l+1)), (R((l*l-m*m)*(l*l-4))/(l*l*(4*l*l-1))).sqrt()
def bands(m,c,n):
    x,y=zip(*(xcoef(l,m) for l in range(m,m+n+2)))
    d=[l*(l+1)-2-4*c*x[j]-c*c*(x[j]**2+y[j]**2+y[j+1]**2) for j,l in enumerate(range(m,m+n))]
    e=[-c*y[j+1]*(4+c*(x[j]+x[j+1])) for j in range(n)]
    f=[-c*c*y[j+1]*y[j+2] for j in range(n)]
    return d,e,f

def matrix(m,c,n):
    d,e,f=bands(m,c,n)
    A=Mat(n,n)
    for j in range(n):
        A[j,j]=d[j]
        if j: A[j-1,j]=A[j,j-1]=e[j-1]
        if j>1: A[j-2,j]=A[j,j-2]=f[j-2]
    return A

def guess(m,c,n=32):
    v=matrix(m,c.mid(),n).eig(algorithm='approx')
    return min(v,key=lambda x:float(x.real)).mid()

def eig(m,c,N,K):
    """Fixed point in finite modal coordinates plus a weighted spherical tail."""
    A=matrix(m,c,N+2)
    B=Mat([r[:N] for r in A.tolist()[:N]])
    vals,Q=B.mid().eig(right=True,algorithm='approx')
    ix=sorted(range(N),key=lambda j:float(vals[j].real))
    lam=[vals[j].mid() for j in ix]
    # Rescale for good conditioning. Inversion must succeed in balls.
    T=Mat([[Q[i,j].mid() for j in ix] for i in range(N)])
    T=Mat([[z.mid() for z in row] for row in (T*Mat([[1/abs(T[j,j]) if j==i else 0 for j in range(N)] for i in range(N)])).tolist()])
    U=T.inv()
    res=U*(B*T-Mat([[T[i,j]*lam[j] for j in range(N)] for i in range(N)]))
    rows=res.tolist()
    off=Mat([[A[i,N+j] for j in range(2)] for i in range(N)])
    lo=(off.transpose()*T).tolist()
    hi=(U*off).tolist()
    # Tail norm sum w_j |v_j|, w_N=1. Exponential growth only for the parent.
    rho=8 if m==2 else 1
    V=4*mag(c)*3*rho+mag(c)**2*9*rho*rho
    F=mag(c)*4+mag(c)**2
    tnorm=max(sum(mag(z) for z in row) for row in T.transpose().tolist())
    out=[]
    for k in range(K):
        d=[R(1) if j==k else abs(lam[j]-lam[k]).lower() for j in range(N)]
        tail=((N+m)*(N+m+1)-2-mag(lam[k])).lower()
        check(min(d)>0 and tail>0,'separation')
        # Neumann test for the normalized residual using column sums.
        def finite(j):
            return sum(mag(rows[i][j])/d[i] for i in range(N))+(mag(lo[0][j])+rho*mag(lo[1][j]))/tail
        # The dense block is bounded collectively, with the kth column evaluated separately.
        if k==0:
            resnorm=max(sum(mag(z) for z in row) for row in res.transpose().tolist())
            lonorm=max(mag(x)+rho*mag(y) for x,y in zip(*lo))
        dinv=1/min(*d,tail)
        q=max(resnorm*dinv+lonorm/tail,V/tail+max(sum(mag(hi[i][j])/d[i] for i in range(N))/rho**j for j in range(2)))
        eps=plus(2*finite(k)+R('1e-300'))
        check(q+2*eps*dinv<R('.5'),'angular contraction',k,q,eps)
        vector=[T[i,k] for i in range(N)]
        # Superseding bound on the physical eigenvector error in weighted l1.
        err=plus(eps*max(tnorm,R(1)))
        out.append((pad(lam[k],eps),vector,err))
    for j in range(K-1): check(out[j][0].real<out[j+1][0].real,'ordering')
    return out

def basis(m,N):
    """Spherical polynomials including unit-sphere normalization and azimuth suppressed."""
    x=Poly([0,1])
    c=(R((2*m+1)*factorial(2*m))/(4*R.pi()*factorial(m-2)*factorial(m+2))).sqrt()/2**m
    v=[(1+x)**((m+2)//2)*(1-x)**((m-2)//2)*c]
    for j in range(N-1):
        a,b=xcoef(m+j,m)
        v.append(((x-a)*v[-1]-(b*v[-2] if j else 0))*(1/xcoef(m+j+1,m)[1]))
    return v

def bound(p,r=1):
    return plus(sum(abs(z)*r**i for i,z in enumerate(p.coeffs())))
def parent_poly(pair):
    _,v,err=pair
    # Factored Y_22, compute p after normalising its first coefficient.
    check(mag(v[0])>err and abs(v[0]).lower()>err,'phase')
    v=[z/pad(v[0],err) for z in v]
    x=Poly([0,1])
    pol=[Poly([(R(5)/(4*R.pi())).sqrt()/4])]
    for j in range(len(v)-1):
        a,b=xcoef(2+j,2)
        pol.append(((x-a)*pol[-1]-(b*pol[-2] if j else 0))*(1/xcoef(3+j,2)[1]))
    p=sum((f*t for f,t in zip(pol,v)),Poly([]))
    N=len(v)
    # Real-axis Markov inequality with weight (1+x)^4.
    check(N>=32,'angular depth')
    M=8*(N+1)**7
    et=plus(M*err/abs(pad(pair[1][0],err)).lower())
    norm=sum(abs(pad(t,err)/pad(pair[1][0],err))**2 for t in pair[1])+R(0,plus((err/abs(pad(pair[1][0],err)).lower())**2))
    return p,et,norm

def project(pairs,c):
    K=len(pairs)
    N=len(pairs[0][1])
    Y=basis(4,N)
    projs=[]
    cols=[]
    left=[]
    for k,(E,v,err) in enumerate(pairs):
        h=sum(abs(z)**2 for z in v)
        extra=plus(2*h.sqrt()*err+err**2)
        t=pad(sum(z*z for z in v),extra)
        check(abs(t)>R('.4'),'self orthogonality')
        comp=pad(v[0],err)/t
        cols.append([pad(z,err) for z in v])
        left.append([z/t for z in cols[-1]])
        norm=(h+R(0,extra)).sqrt()
        proj=sum((Y[i]*z for i,z in enumerate(v)),Poly([]))
        sph=norm*pad(v[k],err)/abs(pad(v[k],err))/t if k<3 else None
        projs.append((proj,err,comp,sph))
    # I-P has small first K rows. Include the infinite residual columns.
    A=Mat(cols).transpose()
    B=Mat(left)
    rem=Mat([[int(i==j) for j in range(N)] for i in range(K)])-Mat(A.tolist()[:K])*B
    tail=sum(p[1]*sum(mag(z) for z in row) for p,row in zip(projs,B.tolist()))
    small=sum(mag(z)**2 for z in rem.entries()).sqrt()+tail
    check(small<R('.5'),'complement leakage',small)
    rem0=sum(abs(z) for z in rem.tolist()[0])+sum(p[1]*abs(row[0]) for p,row in zip(projs,B.tolist()))
    # Conservative operator norm via sum of rank-one norms.
    pnorm=1+sum(sum(abs(z) for z in row)*sum(abs(z) for z in col) for row,col in zip(B.tolist(),cols))*2
    return projs,plus(rem0*pnorm),R(3)*((K+4)*(K+5)-2)/4
