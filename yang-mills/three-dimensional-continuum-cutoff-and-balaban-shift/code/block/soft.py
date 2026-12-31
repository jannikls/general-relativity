from itertools import product,combinations
def geometry():
    def kind(x,i):
        ones=[j for j in range(3) if x[j]%2]
        if i not in ones and all(j<i for j in ones):return 0
        if ones==[i]:return 1
        return 2
    xs=list(product(range(2),repeat=3))
    free=[(x,i) for x in xs for i in range(3) if kind(x,i)==2]
    def e(x,i):
        y=tuple(t%2 for t in x)
        return (free.index((y,i)) if kind(y,i)==2 else -1,tuple(t//2 for t in x),int(i==1 and kind(y,i)==1))
    def step(x,i):return [t+(j==i) for j,t in enumerate(x)]
    return [[e(x,i),e(step(x,i),j),e(step(x,j),i),e(x,j)] for x in xs for i,j in combinations(range(3),2)]

def coefficients():
    from flint import fmpq as Q, fmpq_mat as Matrix
    rows = geometry()
    signs = [1,1,-1,-1]
    # Taylor coefficients of exp(h t).
    def phase(h):
        return [Q(1), Q(h), Q(h*h,2)]
    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(3)]
    def add(a,b):
        return [x+y for x,y in zip(a,b)]
    def scale(a,s):
        return [s*x for x in a]
    K = [Matrix(14,14) for _ in range(3)]
    b = [Matrix(14,1) for _ in range(3)]
    for row in rows:
        for (i,u,_),s in zip(row,signs):
            if i<0:continue
            for (j,v,w),r in zip(row,signs):
                for l,f in enumerate(phase(v[0]-u[0])):
                    if j<0:b[l][i,0]-=s*r*f*w
                    else:K[l][i,j]+=s*r*f
    y=[]
    for i in range(3):
        c=b[i]
        for j in range(1,i+1): c=c-K[j]*y[i-j]
        y.append(K[0].solve(c))
    out=[]
    tree=0
    for row in rows:
        f=[Q(0)]*3
        c=[]
        for (i,u,w),s in zip(row,signs):
            a=mul(phase(u[0]),[v[i,0] for v in y] if i>=0 else [Q(w),Q(0),Q(0)])
            c.append(f if s>0 else add(f,scale(a,-1)))
            f=add(f,scale(a,s))
        assert not f[0]
        tree+=f[1]**2
        for j,(a,u,_) in enumerate(row):
            if a<0:continue
            for k,(b,v,_) in enumerate(row):
                if b<0:continue
                g=signs[j]*signs[k]
                h=add(add(c[j],scale(c[k],-1)),scale(f,Q(1 if j<k else -1,2)))
                d=scale(mul(h,phase(-u[0])),g if j!=k else 0)
                out.append((a,b,*(v[i]-u[i] for i in range(3)),g,*d,
                            g*(2*h[0]*h[2]-h[1]**2),-g*f[1]**2))
    assert tree==Q(1,2)
    return ''.join(' '.join(map(str,row))+'\n' for row in out)

if __name__=='__main__':
    print(coefficients(),end='')

# Coefficients of det K. Every permutation and sign of an index is included once.
orbit = {(0,0,0):1227072, (1,0,0):-157372, (1,1,0):4336, (1,1,1):1677,
         (2,0,0):6232, (2,1,0):336, (2,1,1):-6, (2,2,0):4, (2,2,1):-2,
         (3,0,0):-60, (3,1,0):-2, (3,1,1):1}

def det_check():
    """343 exact Laurent evaluations and an exact bound on the cubature cost."""
    from flint import fmpq as Q, fmpq_mat as Matrix
    def terms():
        for k in product(range(-3,4),repeat=3):
            c=orbit.get(tuple(sorted(map(abs,k),reverse=True)),0)
            if c:yield k,c
    d=dict(terms())
    rows=geometry()
    for a in range(3):
        assert len({i for r in rows for i,u,_ in r if i>=0 and u[a]})==3
    for z in product(range(1,8),repeat=3):
        def power(k):return Q(z[0])**k[0]*Q(z[1])**k[1]*Q(z[2])**k[2]
        A=Matrix(24,14)
        B=Matrix(14,24)
        for h,row in enumerate(rows):
            for (i,u,_),s in zip(row,(1,1,-1,-1)):
                if i>=0:
                    A[h,i]+=s*power(u)
                    B[i,h]+=s/power(u)
        assert (B*A).det()==sum(c*power(k) for k,c in d.items())
    assert sum(d.values())==393216
    assert sum(c*k[0]**2 for k,c in d.items() if c>0)==111616<2*157372
    r=Q(14,5)
    lower=393216-sum(abs(c)*((r**k[0]+r**(-k[0]))/2-1) for k,c in d.items())
    assert lower>134659
    factor2=(6*(Q(2**20)/lower)**4/(r**32-1))**2*sum(r**(2*j) for j in range(-14,15))
    assert 4000**2*factor2<1
    print('det K matched at 343 points. Real lower bound 393216, annulus bound',lower)
    print('Alias factor < 1/4000. Factor squared times 4000^2 =',float(4000**2*factor2))
