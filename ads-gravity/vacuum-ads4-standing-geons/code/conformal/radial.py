if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
from curvature import *
from flint import fmpq_series as series,ctx
ctx.cap=48
@cache(None)
def expand(b,h):
    t=series([0,1]).asin()
    return (series([1,0,-1]).sqrt()**b*t**h).coeffs()
def rows(r):
    return {(a,b,i,h):v for a,u in enumerate(r) for (b,i,h,_,_,_),v in u.terms().items()}
@cache(None)
def col(l,f,p,a,b,i,h,omega):
    v=[zero]*(4 if p=='p' else 2)
    v[a]=L(C**b*X**h,i)
    M=rw(l,0,f,p,v)
    r=rows(project(ein([M],1,omega)[0][1]).get((l,0,f,p),[]))
    # smoothness at the origin and AdS Dirichlet at infinity
    if p=='p':lo=[l,l,l,l+1][a]
    else:lo=l+1+a
    if not l and a==1:lo=2
    for j,u in enumerate(expand(b,h)[:max(0,lo-i)]):
        if u:r[10+a,0,i+j,0]=u
    if not b:r[20+a,0,0,h]=Q(1)
    return r
def lin(cols,rhs,free=False):
    keys=sorted(set().union(*cols,rhs))
    A=fmpq_mat([[a.get(k,0) for a in cols]+[-rhs.get(k,0)] for k in keys])
    B,n=A.rref()
    piv=[]
    for i in range(n):
        j=next(j for j in range(len(cols)+1) if B[i,j])
        if j==len(cols):return None
        piv.append(j)
    V=[Q(0)]*len(cols)
    if free:
        assert n==len(cols)-1,(n,len(cols))
        q=next(j for j in range(len(cols)) if j not in piv)
        V[q]=Q(1)
    for i,j in enumerate(piv):V[j]=-B[i,q] if free else B[i,len(cols)]
    return V
def solve(l,f,p,n,rhs,extra=[],height=2,top=20,low=-10,free=False,omega=3):
    cols=[];key=[]
    for a in (range(4) if p=='p' and l else ([1,3] if not l and f and n==3 else range(2))):
        odd=a==(3 if p=='p' else 1)
        if odd and not f and p=='p':continue
        for h in range(height+1):
            b=(n+odd+h)%2
            for i in range(low,top+1):
                if (i+h+odd)%2:continue
                key.append((a,b,i,h))
                cols.append(col(l,f,p,a,b,i,h,omega))
    V=lin(cols+list(map(rows,extra)),rows(rhs),free)
    if V is None:raise ValueError(('no solution',l,f,p,n,len(cols)))
    v=[zero]*(4 if p=='p' else 2)
    for (a,b,i,h),u in zip(key,V):
        if u:v[a]+=L(C**b*X**h*u,i)
    return v,V[len(cols):]
if __name__=='__main__':
    print(solve(2,1,'p',1,[],height=0,top=6,low=0,free=True))
