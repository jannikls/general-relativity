"""Check the rectangular estimates by radial moments and exact powers, without taking logs."""
from controls import Q, math, Path, readball, powers, lru_cache
N=200
@lru_cache(None)
def moment(d,n):
    if d==1:return 1
    total=0
    for k in range(n+1):
        a,r=divmod(math.comb(n,k)*math.comb(n+1,k),k+1)
        assert r==0
        total+=a*moment(d-1,k)
    return total
D=10**62
def bounds(v):
    x=int(v*D)
    return Q(x,D),Q(x+2,D)
@lru_cache(None)
def series(d,p,y):
    # y is the square of the argument. Use a single exponential majorant.
    assert y*(d*p)**2<=64**2 and 2*Q(64**402,math.factorial(402))<Q(1,D)
    s=Q(0)
    for n in range(N,-1,-1):
        s=moment(d,n)*moment(p,n)+s*y/(4*(n+1)*(n+2))
    return bounds(s)
def run():
    rows=Path('logs/rectangles256.log').read_text().splitlines()[:-1]
    cases=[]
    for row in rows:
        name,w,height,b2,k,*f=row.split()
        w,b2,k=map(int,(w,b2,k))
        assert name=='rectangle' and height=='2' and k==(b2+1)//2
        cases.append((w,b2))
        U,L,h,R,s,r,a,t,x,q=map(readball,f)
        dlist,p=([2,2,2,2,4],3) if w==2 else ([2,2,3,3,3,4],4)
        b=Q(b2,2);z=series(1,1,b*b)
        l=[Q(1),Q(1)];u=[Q(1),Q(1)]
        m=math.lcm(p,*(3*d-1 for d in dlist))
        for d in dlist:
            j=Q(3*d-1,2)
            high=series(d,p,b*b)
            low=series(1,1,b*b*j)
            for i in [0,1]:
                u[i]*=high[i]
                l[i]*=low[i]**(m*2*d//(3*d-1))
        assert (h[0]*z[1]**sum(dlist))**p<u[0]<=u[1]<(h[1]*z[0]**sum(dlist))**p
        assert R[0]**m*l[1]<u[0]**(m//p)<=u[1]**(m//p)<R[1]**m*l[0]
        char,e=powers(2,b,85,2)
        assert e<Q(1,D)
        v=char[1,0]/(2*char[0,0]);sig=1+char[2,0]/char[0,0]-4*v*v
        assert s[0]*h[0]*R[0]<sig/(v**(-4)+4*v*v)<s[1]*h[1]*R[1]
        assert 0<s[0]<r[0] and r[1]<1
        assert (R[0]-1)/(R[0]+1)<=r[1] and (R[1]-1)/(R[1]+1)>=r[0]
        for c,n,g in [(s,k,a),(r,k,t),(r,2*k,x)]:
            assert c[0]**n<=g[1] and c[1]**n>=g[0]
        assert t[0]*(2*w+1)/2<=q[1] and t[1]*(2*w+1)/2>=q[0]
        assert x[1]<1 and (q[1]<1)==(b2==2 or (w==2 and b2==3))
    assert cases==[(w,b) for w in (2,3) for b in (2,3,4,6,8)]
    print('Independent rectangular slab moment bounds OK',flush=True)
if __name__=='__main__':run()
