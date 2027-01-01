"""Independent Q[u]/u^3 computation. No upstream module, log, or formula for beta jets used."""
from flint import fmpq as Q, fmpq_poly as P, ctx
from hashlib import sha256
ctx.threads=1
def require(cond,where):
    if not cond: raise ArithmeticError(where)
N=1024
u=P([0,1])
mod=u**3
# base includes factors 1..n-2. Cancel before multiplying and truncating.
base=P([1])
H=Z=D=Q(0)
squares=[Q(0)]
tot=[[Q(0)]*4 for _ in range(3)]
hashes=[sha256() for _ in range(3)]
def line(a):return ('|'.join(map(str,a))+'\n').encode()
for n in range(1,N+1):
    w=Q(1,n)
    last=(1+u/(n-1)) if n>1 else P([1])
    numer=(1+(n+1)*u/(n-1)) if n>1 else P([2])
    cross=1+u*(n+u)/(n+1)
    D+=w**4-4*H*w**3
    Z+=w**3
    squares.append(squares[-1]+w*w)
    for k in range(3):
        rs=(base*last**(2-k)*numer**k % mod)/n**2
        rt=(base*last**2*cross**k % mod)/n**2
        updates=[(rs[0]/n-rs[1]-rt[1])/n,rs[2]-rt[2],rs[0]/n,rt[0]/n]
        a,b,o,s=tot[k]=[x+y for x,y in zip(tot[k],updates)]
        m=k*(k-1)//2
        require(a-m==D+Q(k,n*(n+1)),('A',n,k))
        require(m-b==m*(w*w+Q(1,(n+1)**2))+Q(k,n*(n+1))*(2*H+w),('B',n,k))
        require(o-Z==2**k-1 and s==Z,('diag',n,k))
        if n>=2:
            require(0<D<=Q(4,n//2),('D',n))
            require(0<=m-b<=2*m*w*w+2*k*w,('B tail',n,k))
        hashes[k].update(line(tot[k]))
    base=(base*last**2)%mod
    H+=w
# Different grouping into shells max(i,j)=r, subtract the double-counted diagonal.
corner=sum((2*(squares[r]-squares[N-r])-Q(1,r*r))/(r*r) for r in range(N//2+1,N+1))
require(D==corner,'square minus triangle')
lo=Q(1,2*(N+1)**2)
hi=Q(1,2*N*N)
print('D_1024 exact shell match. zeta(3) - H3 lies strictly between',lo,hi)
for k,(a,b,o,s) in enumerate(tot):
    X=k*(k-1)//2
    require(X<o+lo and s+lo>X,('strict slack',k))
    print('k',k,'prefix count',N,'X',X,'all-prefix stream',hashes[k].hexdigest())
    print('endpoint',sha256(line(tot[k])).hexdigest())
    for name,value in [('A-X',a-X),('X-B',X-b)]:
        floor=(value*10**15).floor()
        require(floor<=value*10**15<floor+1,'outward')
        print(name,'in [', floor,',',floor+1,') * 10^-15')
print('PASS 12288 prefix component comparisons, exact residues on both channels and remainder checks')
