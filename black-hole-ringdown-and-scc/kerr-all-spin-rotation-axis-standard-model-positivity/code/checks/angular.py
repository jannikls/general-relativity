"""Re-enclose every supplied matter prefix on two half cells.
Independent dimension, threshold and evaluation algorithm. Inputs are
printed claims only, no target imports. Use python-flint and NumPy."""
import numpy as np
from flint import arb as A, ctx
from pathlib import Path
import sys
if not __debug__: raise SystemExit("use ordinary Python")
ctx.prec=224
size=36
path=Path(sys.argv[1])
def norm(v): return sum(t*t for t in v).sqrt()
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def jacobi(code):
    s=A(abs(code))/2
    ell=[s+i for i in range(size+3)]
    def X(i,j):
        if i==j:return s*s/(ell[i]*(ell[i]+1))
        if abs(i-j)>1:return A(0)
        l=ell[max(i,j)]
        return (l-s)*(l+s)/(l*((2*l-1)*(2*l+1)).sqrt())
    Z={(i,j):X(i,j) for i in range(size+3) for j in range(max(0,i-1),min(size+3,i+2))}
    ZZ={}
    for (i,k),x in Z.items():
        for j in range(max(0,k-1),min(size+3,k+2)):
            ZZ[i,j]=ZZ.get((i,j),A(0))+x*Z[k,j]
    return s,[(l+A(1)/2)**2 for l in ell],[(l+A(1)/2).sqrt() for l in ell],Z,ZZ
def prove(code,start,claims,op):
    s,D,pole,X,Y=op
    # midpoint of [start/200,(start+1)/200]
    a=A(2*start+1)/400
    drift=((abs(code)*2+2*(a+A(1)/400))/400).upper()
    coupling=a*a+abs(code)*a
    J={(i,j):(D[i]+a*a-code*a if i==j else A(0))-a*a*y-code*a*X.get((i,j),0)
       for (i,j),y in Y.items() if i<size+2 and j<size}
    proposal=np.zeros((size,size))
    for (i,j),v in J.items():
        if i<size:proposal[i,j]=float(v)
    eig,U=np.linalg.eigh(proposal)
    def inertia(cut,penalty):
        # Schur elimination on the finite symmetric five-diagonal block,
        # charging the last two rows against the omitted tail for a lower bound.
        diag=[J[i,i]-cut-(penalty if i>=size-2 else 0) for i in range(size)]
        links=[J[i,i+1] for i in range(size-1)]
        neg=0
        for i in range(size):
            z=diag[i]
            assert z>0 or z<0
            neg+=int(z<0)
            if i+1<size:diag[i+1]-=links[i]**2/z
            if i+2<size:
                t=J[i,i+2]
                links[i+1]-=t*links[i]/z
                diag[i+2]-=t*t/z
        return neg
    count=(len(claims)+1)//2
    # A single absolute tolerance at the midpoint. No float proposal is
    # trusted until both inertia tests pass.
    err=A('1e-9')
    low=[];high=[]
    for j in range(count):
        q=A(float(eig[j]))
        assert D[size]-4*s*a-coupling>q+err
        assert inertia(q-err,coupling)==j and inertia(q+err,0)==j+1
        low.append((q-err-drift).lower());high.append((q+err+drift).upper())
        assert low[j]*10**8>=claims[2*j],(code,start,j,'energy',low[j],claims[2*j])
    for j in range(count-1):
        f=[A(float(t)) for t in U[:,j]]
        L=norm(f); f=[x/L for x in f]
        mid=A(float(eig[j]))
        action=[A(0)]*(size+2)
        for (i,h),v in J.items():action[i]+=v*f[h]
        resid=norm([y-mid*x for x,y in zip(f+[0,0],action)])+drift
        gap=low[j+1]-mid
        if j:gap=min(gap,mid-high[j-1])
        assert gap>resid
        angle=resid/gap
        shift=s*s-(4*s*(a+A(1)/400) if code>0 else 0)
        # Try multiple independent positive graph shifts on the same error.
        def upper(B):
            rho=(resid+abs(mid+B-shift)*angle)*((B+A('.4732'))/2).sqrt()/B
            return ((abs(dot(f,pole))+rho)**2/(1-angle**2)).upper()
        B=max(A(1),(mid-shift).upper())
        u=min(upper(B),upper(B*2),upper(B/2))
        assert u*10**8<=claims[2*j+1],(code,start,j,'mass',u,claims[2*j+1])
    return count
for code in [-2,2,-1,1]:
    rows=(path/f'l{code}.txt').read_text().splitlines()
    assert len(rows)==600
    op=jacobi(code)
    n=0
    for i,r in enumerate(rows):
        index,*v=map(int,r.split())
        assert i==index and len(v)%2
        for h in (0,1):n+=prove(code,2*i+h,v,op)
    print(code,'subcells',1200,'energies',n,'point bounds',n-1200,flush=True)
print('ANGULAR_OK')
