"""Arb inertia bisection. Exact input is the IEEE value from the double scan."""
from flint import arb, fmpq as R, ctx
ctx.prec=2048
ctx.threads=1
a,Q,w,seed,neg=map(float,[row for row in open("minimum.log") if row.startswith("record")][-1].split()[1:])
print('binary input',a,Q,w,seed,neg)
a,Q,w,seed=map(lambda z: R(*z.as_integer_ratio()),[a,Q,w,seed])
x=Q**2; z=a*w; C=3/(2*Q); t=-2*Q*z/(1-x); H=-z*(1+x)/(1-x)
def norm(n,i):
    v=R(2**(2*i+1),2*n+2*i+1)
    for k in range(1,i+1): v*=R(n+k,n+i+k)
    return v
def up(n,i):
    return arb(R((n+1)*(n+2*i+1),(2*n+2*i+1)*(2*n+2*i+3))).sqrt()
def matrix(n):
    M=[[arb(0) for _ in range(4)] for j in range(2*n-1)]
    def put(i,j,v):
        if i>j:i,j=j,i
        M[i][j-i]=arb(v)
    for j in range(n):
        put(2*j,2*j,-C)
        if j+1<n:
            put(2*j,2*j+2,-t*up(j,1))
            put(2*j+1,2*j+1,C)
            if j+2<n: put(2*j+1,2*j+3,t*up(j,2))
        if j: put(2*j-1,2*j,-arb(j*(j+3)).sqrt())
        A=R((j+4)*(j+3),(2*j+4)*(2*j+3))
        if j+1<n: put(2*j,2*j+1,H*A*arb(norm(j,2)/norm(j,1)).sqrt())
        if j>=2:
            B=R(2*(j+1)-A*(j+2)*(j+1),j*(j-1))
            put(2*j-3,2*j,H*B*arb(norm(j-2,2)/norm(j,1)).sqrt())
    return M
def inertia(M,y):
    K=[r[:] for r in M]; count=0
    for i,row in enumerate(K):
        d=row[0]-y
        if not (d>0 or d<0):
            raise AssertionError('d>0 or d<0')
        count+=int(d<0)
        size=min(4,len(K)-i)
        for j in range(1,size):
            f=row[j]/d
            for k in range(j,size):K[i+j][k-j]-=f*row[k]
    return count
def val(y):
    L=Q*y; k=2*z/(1-x)
    F=(L-arb(3)/2)*(L**2-arb(9)/4+2*x)+k*k*x*x*(arb(5)/2-2*x-L)
    G=x*k*(L**2-x*x*k*k+(1-2*x)*L+3*x-arb(15)/4)
    return (F+G)*(F-G)/x**3
print('N at rounded Ritz input',val(arb(seed)).str(35))
if not (val(arb(seed))<0):
    raise AssertionError('expected the archived negative seed')
for n in [50,70,100]:
    M=matrix(n)
    lo=seed-R(1,10000000);hi=seed+R(1,10000000)
    i=inertia(M,lo)
    if not (inertia(M,hi)==i+1):
        raise AssertionError('inertia(M,hi)==i+1')
    for _ in range(155):
        m=(lo+hi)/2
        if inertia(M,m)==i:lo=m
        else:hi=m
    if not (inertia(M,hi)==inertia(M,lo)+1):
        raise AssertionError('inertia(M,hi)==inertia(M,lo)+1')
    y=arb(lo).union(arb(hi))
    if not (i==n-1 and val(y)>0):
        raise AssertionError((n,i,y,val(y)))
    print(n,i,y.str(55),val(y).str(34),flush=True)
