"""Differentiate at rectangular matrices, contract actual coefficient arrays,
and integrate the colour moments with an octahedral cubature."""
from axis import calculus,units,qs,ps,evaluate,F,product,prod,combinations_with_replacement,factorial
from collections import defaultdict
from itertools import combinations
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def transpose(X):return list(zip(*X))
def mm(X,Y):return [[dot(x,y) for y in transpose(Y)] for x in X]
def tr(M):return sum(row[i] for i,row in enumerate(M))
def det(G):
    a,b,c=G
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
def inv(X):
    G=mm(X,transpose(X))
    U=sum(G[i][i]*G[j][j]-G[i][j]**2 for i,j in combinations(range(3),2))
    x=[r[0] for r in X]
    y=[dot(r,x) for r in G]
    return tr(G),U,det(G),dot(x,x),dot(x,y),dot(y,y)
def cartesian(X):
    # Seven-point stencils are identities up to degree six in each entry.
    n=len(X[0]);values=inv(X)
    _,_,delta,metric=calculus(n)
    first=[[] for i in units]
    second=[0]*6
    for i,j in product(range(3),range(n)):
        samples=[]
        for t in range(-3,4):
            X[i][j]+=t;samples.append(inv(X));X[i][j]-=t
        for k,r in enumerate(transpose(samples)):
            first[k].append(F(dot(r,[-1,9,-45,0,45,-9,1]),60))
            second[k]+=F(dot(r,[2,-27,270,-490,270,-27,2]),180)
    for i,h in enumerate(units):
        assert second[i]==evaluate(delta(h),values)
    for (i,j),val in metric.items():
        assert dot(first[i],first[j])==evaluate(val,values)
    # Check every raw product, including terms killed by harmonic projection.
    for i,j in combinations_with_replacement(range(1,4),2):
        q=[evaluate(q,values) for q in qs]
        cross=sum(8*q[i-r+t]*q[j-1-t+r] for r in range(i) for t in range(j))
        assert cross==2*dot(first[i+2],first[j+2])
    if n>=3 and values[2]:
        assert 2*values[2]*second[2]-dot(first[2],first[2])==4*(n-3)*values[2]*values[1]

# Commutative polynomials in xi stored as sorted index multisets.
def mul(p,q):
    r=defaultdict(int)
    for a,c in p.items():
        for b,d in q.items():r[tuple(sorted(a+b))]+=c*d
    return r
def lap(p):
    r=defaultdict(int)
    for a,c in p.items():
        for i,j in combinations(range(len(a)),2):
            if a[i]==a[j]:r[a[:i]+a[i+1:j]+a[j+1:]]+=2*c
    return r
def quad(M):
    p=defaultdict(int)
    for i,j in product(range(len(M)),repeat=2):p[tuple(sorted([i,j]))]+=M[i][j]
    return p
def fischer(X):
    n=len(X[0]);M=mm(transpose(X),X)
    Q=[None];powers=[n];v=M
    for i in range(1,13):
        Q.append(quad(v));powers.append(tr(v));v=mm(v,M)
    R={(i,i):1 for i in range(n)}
    tag=list(combinations_with_replacement(range(1,min(4,n)),2))
    harmonics={}
    for i,j in tag:
        f=mul(Q[i],Q[j]);df=lap(f)
        terms=[(f,1),(mul(R,df),-F(1,2*(n+4))),(mul(mul(R,R),lap(df)),F(1,8*(n+2)*(n+4)))]
        H=defaultdict(int)
        for t,c in terms:
            for a,k in t.items():H[a]+=c*k
        assert not any(lap(H).values())
        harmonics[i,j]=H
        axis=evaluate(qs[i],inv(X))*evaluate(qs[j],inv(X))
        assert H[0,0,0,0]==axis-F(powers[i]*Q[j][0,0]+powers[j]*Q[i][0,0]+4*Q[i+j][0,0],n+4)+F(powers[i]*powers[j]+2*powers[i+j],(n+2)*(n+4))
    for (i,j),(k,l) in combinations_with_replacement(tag,2):
        def pair(f,g):
            return sum(c*g.get(a,0)*prod(factorial(a.count(t)) for t in set(a)) for a,c in f.items())
        raw=4*(powers[i+k]*powers[j+l]+powers[i+l]*powers[j+k])+16*powers[i+j+k+l]
        f=mul(Q[i],Q[j]);g=mul(Q[k],Q[l])
        assert pair(f,g)==raw
        assert pair(harmonics[i,j],harmonics[k,l])==raw-F(pair(lap(f),lap(g)),2*(n+4))+F(pair(lap(lap(f)),lap(lap(g))),8*(n+2)*(n+4))
    return len(tag)*(len(tag)+1)//2

def colour(X):
    n=len(X[0]);M=mm(transpose(X),X);sq=mm(M,M);s=tr(M)
    # 2/5 mass on axes and 3/5 on cube vertices, signs modulo negation.
    points=[(v,F(2,15),1) for v in [(1,0,0),(0,1,0),(0,0,1)]]
    points+=[((1,i,j),F(3,20),3) for i,j in product([-1,1],repeat=2)]
    def avg(f):return sum(w*f(x,h) for x,w,h in points)
    for i,j,k,l in product(range(3),repeat=4):
        assert avg(lambda x,h:F(x[i]*x[j]*x[k]*x[l],h*h))==F((i==j and k==l)+(i==k and j==l)+(i==l and j==k),15)
    data=[([dot(v,c) for c in transpose(X)],w,h) for v,w,h in points]
    for i,j in product(range(n),repeat=2):
        assert sum(w*x[i]*x[j]/h for x,w,h in data)==F(M[i][j],3)
        assert sum(w*dot(x,x)*x[i]*x[j]/h**2 for x,w,h in data)==F(s*M[i][j]+2*sq[i][j],15)
    if n<=6:
        for i,j,k,l in product(range(n),repeat=4):
            val=sum(w*x[i]*x[j]*(h*M[k][l]-x[k]*x[l])/(2*h*h) for x,w,h in data)
            assert val==F(4*M[i][j]*M[k][l]-M[i][k]*M[j][l]-M[i][l]*M[j][k],30)
    xi=[i-2 for i in range(n)]
    assert sum(w*dot(xi,x)**4/h**2 for x,w,h in data)==F(sum(dot(xi,r)**2 for r in X)**2,5)

def rank(n):
    # Interpolate all homogeneous Gram quadratics on coordinate directions
    # and their pair sums. Test the three proposed families together.
    v=list(combinations_with_replacement(range(n),2))
    cols=[]
    for a,b in combinations_with_replacement(v,2):
        M=[[0]*n for i in range(n)]
        for i,j in {a,b}:M[i][j]=M[j][i]=1
        H=mm(M,M);s=tr(M)
        row=[s*s,tr(H)]
        for R,c in [(M,s),(H,1)]:
            row+=[c*(n*R[i][j]-int(i==j)*tr(R)) for i,j in v]
        r={(i,i):1 for i in range(n)};f=mul(quad(M),quad(M));d=lap(f)
        t=mul(r,d);u=mul(mul(r,r),lap(d))
        row+=[8*(n+4)*(n+2)*f[z]-4*(n+2)*t[z]+u[z] for z in combinations_with_replacement(range(n),4)]
        cols.append(row)
    pivots={}
    for row in cols:
        for i,x in enumerate(row):
            if x:
                if i not in pivots:
                    pivots[i]=[F(t,x) for t in row];break
                row[:]=[y-x*z for y,z in zip(row,pivots[i])]
    return len(pivots),len(cols)
if __name__=='__main__':
    ranks=[rank(i) for i in (2,3,4)]
    assert ranks==[(6,6),(21,21),(45,55)]
    print('ranks',ranks)
    pairs=0
    for n in list(range(2,62))+[63,68]:
        for seed in range(2):
            X=[[(11*i+5*j*j+7*i*j+seed*(3*j+1))%17-8 for j in range(n)] for i in range(3)]
            if seed:X[2]=[x+y for x,y in zip(X[0],X[1])]
            if n>2:assert bool(inv(X)[2])==(not seed)
            cartesian(X)
            if n<=21:colour(X)
            if n<=6:pairs+=fischer(X)
    print('124 Cartesian checks, 40 colour designs,',pairs,'Fischer contractions')
