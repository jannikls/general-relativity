"""Small connected 3D boxes. Rational disk convolution and color-index enumeration."""
from controls import *
from geometry import *
def disks(n,b):
    D=10**62
    N=16
    raw,e=powers(n,b,100,2*N)
    assert e<Q(1,D**2)*10**12
    a={r:int(x*D/raw[0,0]/dim(n,*r)) for r,x in raw.items()}
    T=sum(b**k/math.factorial(k) for k in range(101))+e
    tail=T/raw[0,0]-Q(sum(dim(n,*r)**2*v for r,v in a.items() if sum(r)<=N),D)
    assert 0<tail<Q(1,10**9)
    assert T<8
    R={}
    for j in [1,5,6]:
        if j==6:
            val=sum(dim(n,*r)**2*v**j for r,v in a.items() if sum(r)<=N)
            one=Q(val,D**j)
            break
        y={}
        for r,v in a.items():
            if j>1 and sum(r)>N:continue
            u=char(n,*r)
            assert sum(u.values())==dim(n,*r) and min(u.values())>0
            y=add(y,u,v**j*dim(n,*r))
        R[j]=y
    den={(0,0):1}
    for t in ([(-2,0)] if n==2 else [(-1,1),(-2,-1),(-1,-2)]):den=mul(den,{(0,0):1,t:-1})
    Z=Q(mul(mul(den,R[1]),mul(R[5],R[5]))[0,0],D**11)
    E=Q(2*sum(dim(n,*r)**2 for r in raw),D)
    S=tail*(tail/(N+2)**2)**4+5*E
    assert 8*8*(2*S+E)+6*E<Q(1,10**49)
    def interval(v):
        i=int(v*10**45)
        assert Q(i,10**45)+Q(1,10**49)<v<Q(i+1,10**45)-Q(1,10**49)
        return [i,i+1]
    return interval(one),interval(Z)
def brute(n):
    # All orientations of all subsets in 2 x 1 x 1 for the defining channels.
    # Integrate each pair with delta or epsilon tensors, triples with epsilon.
    faces={}
    for x in [(0,0,0),(1,0,0)]:
        for i in range(3):
            for y in (x,mov(x,i,1)):
                a,b=(i+1)%3,(i+2)%3
                faces[y,i]=[(l,t) for l,t in zip(square(y,a,b),(1,1,-1,-1))]
    links=defaultdict(list)
    for i,f in enumerate(faces.values()):
        for j,(l,t) in enumerate(f):links[l].append((i,t,4*i+(j+(t==-1))%4,4*i+(j+(t==1))%4))
    L=sorted(links.values(),key=len)
    def calc(q):
        E=[[(q[i]*t,x,y) for i,t,x,y in l if q[i]] for l in L]
        p=list(range(4*len(faces)))
        def find(a):
            while p[a]!=a:a=p[a]
            return a
        eps=[];div=1
        for line in E:
            if not line:continue
            if len(line)==2 and line[0][0]!=line[1][0]:
                for j in (1,2):p[find(line[0][j])]=find(line[1][j])
                div*=n
            else:
                assert len(line)==n and len(set(t for t,x,y in line))==1
                div*=math.factorial(n)
                for j in (1,2):eps.append([a[j] for a in line])
        sites=set(find(i) for i in range(len(p)) if q[i//4])
        constrained=sorted(set(find(i) for row in eps for i in row))
        # Each epsilon is confined to one lattice point. Contract connected blocks.
        todo=[tuple(find(i) for i in e) for e in eps];total=1
        while todo:
            block=[todo.pop()];F=set(block[0])
            while True:
                A=[e for e in todo if F.intersection(e)]
                if not A:break
                for e in A:block.append(e);todo.remove(e);F.update(e)
            value=0
            for t in product(range(n),repeat=len(F)):
                x=dict(zip(F,t));sign=1
                for e in block:
                    z=[x[i] for i in e]
                    if len(set(z))<n:sign=0;break
                    sign*=(-1)**sum(a>b for a,b in combinations(z,2))
                value+=sign
            total*=value
        return Q(total*n**(len(sites)-len(constrained)),div)
    values=Counter();count=0
    for q in product([0,1] if n==2 else [0,-1,1],repeat=11):
        if any(sum(q[i]*t for i,t,x,y in l)%n for l in L):continue
        count+=1
        values[11-q.count(0)]+=calc(q)
    assert count==n**2
    expected={0:1,6:Q(2*(n-1),n**4),10:Q(n-1,n**8)}
    if n==3:expected[11]=Q(2,n**8)
    assert values==expected,(n,values)
    return {i:str(v) for i,v in sorted(values.items())}
if __name__=='__main__':
    for n,b in [(2,Q(1362,1000)),(3,Q(2))]:print(n,brute(n),disks(n,b),flush=True)
