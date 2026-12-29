import sys
if sys.flags.optimize:
    raise SystemExit("Verification requires unoptimized Python. Refusing -O and -OO.")
"""Numerical GMG polar collocation in the similarity speed coordinate."""
from profiles import np,coeff,grid,inside,outside
from scaled import equations
from scipy.linalg import solve
def block(q,s,t,D,X):
    # Columns are K, S K, chi, S chi, psi with centre powers removed.
    a,h,n=X
    m,l,H,da,dh=coeff(q,t,a,h,n)
    t,a,h,n,m,l,H,da=[v[:,None] for v in (t,a,h,n,m,l,H,da)]
    A=2*t*l*D
    K,L,C,M,P=np.eye(5*len(t),dtype=np.result_type(s,float)).reshape(5,len(t),-1)
    def S(i,f):return np.einsum('ij,jk->ik',A,f)+((i+s)*l-s)*f
    return np.array(equations(q,s,t,a,h,n,m,l,H,da,np.einsum("ij,jk->ik",A,t*n),
                    K,L,C,M,P,S(2,K),S(2,L),S(4,C),S(4,M),S(3,P)))

def matrix(q,s,griddata):
    blocks=[]
    for i,(t,D,X) in enumerate(griddata):
        E=block(q,s,t,D,X)
        # remove two redundant centre equations. At sound impose all five
        # on the interior, continuity of all fields, and at the cone all five.
        blocks.append(E)
    a,b=blocks
    n=a.shape[1]
    out=np.zeros((10*n,10*n),dtype=a.dtype)
    out[:5*n,:5*n]=a.reshape(5*n,-1)
    out[5*n:,5*n:]=b.reshape(5*n,-1)
    for i in range(5):
        row=(5+i)*n
        out[row]=0
        out[row,row]=1
        out[row,(i+1)*n-1]=-1
    for i,j in [(1,1),(3,8)]:
        out[i*n]=0
        out[i*n,j*n:(j+1)*n]=(-1.)**np.arange(n)
        out[i*n,[j*n,(j+1)*n-1]]*=.5
    return out

def data(q,N,guess=None):
    X=inside(q,N,guess)
    Y=outside(q,N,X,1/q)
    return [(*grid(q,N,0,1),X),(*grid(q,N,1,1/q),Y)]

def mode(q,s0,N,guess=None):
    grids=data(q,N,guess)
    def f(s):
        M=matrix(q,s,grids)
        row=3*(N+1)
        rem=M[row].copy()
        M[row]=0
        M[row,0]=1
        x=solve(M,np.eye(1,len(M),row).ravel(),check_finite=True)
        return rem@x,x
    s=s0
    for i in range(9):
        val,x=f(s)
        step=val*1e-5/(f(s+1e-5)[0]-val)
        s-=step

        if abs(step)<1.e-10:break
    if not abs(step)<1.e-6:raise ValueError((q,step))
    return s,f(s)[1],grids
if __name__=='__main__':
    for q,s in [(.01,.407),(1/3,-.3676+3.62777j),(.495644,2.47044j)]:
        mode(q,s,36)
