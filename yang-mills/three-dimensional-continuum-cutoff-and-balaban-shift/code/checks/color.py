"""Direct real-space color audit at fixed volume. Gaussian integer generators.
No use of the reduced color formulas, vertex data, or model code."""
from flint import fmpq as Q, fmpq_mat as M, arb, ctx
from pathlib import Path
from itertools import combinations, product
from functools import lru_cache
import sys
assert __debug__
def generators(N):
    G=[]
    for i,j in combinations(range(N),2):
        G.append({(i,j):1,(j,i):1})
        G.append({(i,j):1j,(j,i):-1j})
    for k in range(1,N):
        G.append({(i,i):(1 if i<k else -k) for i in range(k+1)})
    return G
def test(N,name,cert,n,faces):
    # Reconstruct the free saddle derivative using the scalar curl.
    A=M(len(faces),n); b=M(len(faces),1); signs=(1,1,-1,-1)
    for p,row in enumerate(faces):
        for (link,x),sgn in zip(row,signs):
            if link<0:b[p,0]+=sgn*x
            else:A[p,link]+=sgn
    K=A.transpose()*A
    P=K.inv(); v=-P*A.transpose()*b
    assert not (A.transpose()*(A*v+b))
    # Work in the unscaled Hermitian basis. Y=(1,-1[,0]), tr Y^2=2.
    gen=generators(N); Y=(1,-1,0)[:N]
    norm=[sum(int(abs(z)**2) for z in G.values()) for G in gen]
    channels={}
    for i,j in product(range(len(gen)),repeat=2):
        weights=[(r,c,h*gen[j][c,r]) for (r,c),h in gen[i].items() if (c,r) in gen[j]]
        if weights:
            channels[i,j]=weights
            assert sum(h for r,c,h in weights)==(norm[i] if i==j else 0)
    @lru_cache(None)
    def differentiate(phases,j,k):
        # Traverse the actual phase and insertion word left to right. At
        # occurrence j insert generator a before a positive edge, after a negative.
        # Trace over paths r -> c -> r and differentiate the diagonal phases.
        assert j<=k
        word=[]
        for h,x in enumerate(phases):
            insert=[None]*((h==j)+(h==k))
            word+=insert+[x] if h<2 else [x]+insert
        vals=[]
        for (a,b),paths in channels.items():
            first=second=Q(0)
            for r,c,w in paths:
                index=r; angle=Q(0)
                for z in word:
                    if z is None:index=c if index==r else r
                    else:angle+=z*Y[index]
                first-=int(w.imag)*angle
                second-=int(w.real)*angle**2
            # Single occurrence gives anticommutator. For diagonal generators'
            # self-pair this agrees with the product. Linear terms cancel otherwise.
            if j==k:first=Q(0)
            if first:vals.append((1,a,b,first))
            if a==b and second:vals.append((2,a,a,second))
        return vals
    H1={}; tr2=Q(0)
    for row in faces:
        phases=tuple(s*(v[e,0] if e>=0 else Q(w)) for s,(e,w) in zip(signs,row))
        for j,(a,_) in enumerate(row):
            if a<0:continue
            for k,(b,_) in enumerate(row):
                if b<0:continue
                for d,u,l,value in differentiate(phases,min(j,k),max(j,k)):
                    if k<j:u,l=l,u
                    z=value*signs[j]*signs[k]
                    if d==2:tr2+=P[b,a]*z/norm[u]
                    else:
                        if (u,l) not in H1:H1[u,l]=M(n,n)
                        H1[u,l][a,b]+=z
    assert all(H1[l,u]==B.transpose() for (u,l),B in H1.items())
    J={(u,l):P*B/norm[u] for (u,l),B in H1.items()}
    square=Q(0)
    for (u,l),B in J.items():
        square+=sum(x*y for x,y in zip(B.entries(),J[l,u].transpose().entries()))
    assert square>=0
    W=cert[4] or Q(n//14)
    # Hamiltonian loss -log w, Laplace determinant factor +1/2,
    # Wilson curvature W tr(Y^2)/N. Volume reference for flat probes.
    result=N*(tr2-square)/(2*W*sum(y*y for y in Y))
    assert result==cert[N+3]
    assert result!=0
    print(name,'SU',N,'Tr(H^-1 H")',tr2,'Tr((H^-1 H\')^2)',square,'kappa',result)
    if name.endswith(('pi','diag')):
        assert result<0 and square>0
        assert N*(tr2+square)/(4*W)!=result
    else:assert result>0
def conventions():
    ctx.prec=256
    pi=arb.pi()
    for N,B,lower,upper,mt in [(2,275000,-77504,-77353,'0.07918'),(3,435350,-192633,-192255,'0.10232')]:
        xi=arb('0.152859325')
        A=2*pi*(2*N*N-3)/(9*N)+N*(37*xi/12-pi/9)
        c=N*A/(2*pi)
        assert abs(c/2-N*N*arb(mt))<arb('0.00006')
        assert -B<=2*lower<2*upper<B
        print('Moore N',N,'one spacing C',c.str(17),'step C/2',(c/2).str(17),'MT rounded check',(N*N*arb(mt)).str(10))
        print('signed range',Q(-B,200000),Q(B,200000),'floor clearance',Q(2*lower+B,200000))
if __name__=='__main__':
    conventions()
    lines=iter(Path('cases.dat').read_text().splitlines())
    for _ in range(4):
        name,n,f,*x=next(lines).split()
        faces=[]
        for i in range(int(f)):
            data=list(map(int,next(lines).split()))
            faces.append(list(zip(data[::2],data[1::2])))
        for N in (2,3):test(N,name,list(map(Q,x)),int(n),faces)
    print('PASS explicit colors, including flat, sign-reversal and factor controls')
