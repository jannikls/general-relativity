"""Second implementation. Full integer determinants, with independent kinematics."""

def require(ok, detail="certificate check failed"):
    if not ok:
        raise ValueError(detail)

import sys,random,subprocess,math
from itertools import permutations,combinations,product
from collections import Counter
from operator import itemgetter
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
rng=random.Random(int(sys.argv[2]))
primes=(1000003,1000033,1000037)
def minor(x,y):return x[0]*y[1]-x[1]*y[0]
def vec():return (rng.randint(-19,19),rng.randint(-19,19))
def move(x,t,y):return tuple(a+t*b for a,b in zip(x,y))
def point(m,h):
    j=1 if h==m else h
    l=[vec() for _ in range(m)];r=[vec() for _ in range(m)]
    l[0]=(1,0);l[j]=(0,1)
    for k,i in enumerate((0,j)):
        r[i]=tuple(-sum(l[q][k]*r[q][c] for q in range(m) if q not in (0,j)) for c in range(2))
    # A shear to move both hard legs away from coordinate axes
    t=rng.randint(1,11)
    l[j]=move(l[j],t,l[0]);r[0]=move(r[0],-t,r[j])
    require(minor(l[0],l[j])==1)
    return l,r
def table(l,r):
    m=len(l)
    require(all(sum(x[i]*y[j] for x,y in zip(l,r))==0 for i,j in product(range(2),repeat=2)))
    return [minor(a[i],a[j]) if i<m and j<m else 0 for a in (l,r) for i in range(8) for j in range(8)]
def shifted(l,r,j,z):
    x,y=l[:],r[:];x[0]=move(l[0],z,l[j]);y[j]=move(r[j],-z,r[0])
    return x,y
def orbit(m,h,d,g):
    require(len(g)==2*m+d)
    w=[0]*m
    for e in g:
        i,j=(e%64)//8,e%8
        require(0<=e<128 and i<j<m)
        w[i]+=1 if e<64 else -1;w[j]+=1 if e<64 else -1
    require(w==[4]*h+[-4]*(m-h))
    C=Counter()
    for a,b in product(permutations(range(h)),permutations(range(h,m))):
        q=a+b;sign=1;word=[]
        for e in g:
            i,j=q[(e%64)//8],q[e%8]
            if j<i:i,j,sign=j,i,-sign
            word.append((e//64)*64+8*i+j)
        C[tuple(sorted(word))]+=sign
    return [(v,itemgetter(*u)) for u,v in C.items() if v]
def det4(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**i*x*det4([r[:i]+r[i+1:] for r in a[1:]]) for i,x in enumerate(a[0]))
def volumes(l,r):
    p=[[a*b for a in x for b in y] for x,y in zip(l,r)]
    return [det4([p[i] for i in I]) for I in combinations(range(6),4)]
def ftop(l,r,j,reverse):
    # At most affine in z by rank-one shift, including when both legs occur.
    def at(z):
        if not reverse:return volumes(*shifted(l,r,j,z))
        x,y=l[:],r[:];x[j]=move(l[j],z,l[0]);y[0]=move(r[0],-z,r[j])
        return volumes(x,y)
    a,b,c=map(at,range(3))
    slopes=[]
    for I,u,v,w in zip(combinations(range(6),4),a,b,c):
        require(u+w==2*v)
        if 0 not in I and j not in I:require(u==v);slopes.append(u)
        else:slopes.append(v-u)
    return math.prod(slopes)
def evaluate(orbit,t):
    return sum(v*math.prod(get(t)) for v,get in orbit)
def determinant(A):
    raw=str(len(A))+'\n'+'\n'.join(' '.join(map(str,row)) for row in A)+'\n'
    s=subprocess.check_output(['./exactdet'],input=raw.encode()).decode().strip()
    z=int(s);require(z)
    mods=[z%p for p in primes]
    require(all(mods),mods)
    return str(z),mods
def verify(m,h,d,n,graphs):
    require(len(graphs)==n)
    O=[orbit(m,h,d,g) for g in graphs]
    require(all(O))
    j=1 if h==m else h
    for blind in ([False,True] if m==6 and d==0 else [False]):
        rows=[]
        echelon=[{} for _ in primes]
        for k in range(n+50):
            while True:
                l,r=point(m,h)
                if minor(r[0],r[j])==0:continue
                factor=ftop(l,r,j,h<m) if blind else 1
                if factor:break
            # Mixed: opposite shear (lambda_j += z lambda_0) has balanced
            # growth 4+degree, so the value at zero is already a high coefficient.
            if h<m:T=[(1,table(l,r))]
            else:T=[((-1)**z*math.comb(4,z),table(*shifted(l,r,j,z))) for z in range(5)]
            row=[factor*sum(c*evaluate(o,t) for c,t in T) for o in O]
            tests=[]
            for p,basis in zip(primes,echelon):
                v=[a%p for a in row]
                for i,u in sorted(basis.items()):
                    v=[(a-v[i]*b)%p for a,b in zip(v,u)]
                if not any(v):break
                i=next(i for i,x in enumerate(v) if x)
                tests.append((i,[a*pow(v[i],-1,p)%p for a in v]))
            if len(tests)==len(primes):
                rows.append(row)
                for basis,(i,v) in zip(echelon,tests):basis[i]=v
            if len(rows)==n:break
        require(len(rows)==n,(m,h,d,len(rows)))
        s,mods=determinant(rows)
        print('FC6' if blind else 'base',m,h,d,n,'det_mod',*mods,'det_Z',s,flush=True)
dims={tuple(v[:3]):v[-1] for v in (list(map(int,l.split())) for l in open('dimensions.txt')) if v[-1]}
G=None
for line in open(sys.argv[1]):
    w=line.split()
    if w[0]=='class':
        require(G is None)
        m,h,d,n=map(int,w[1:5])
        expected=dims.pop((m,h,d))
        require(expected==n)
        G=[]
    elif w[0]=='pivot':G.append(list(map(int,w[4:])))
    else:
        require(w[0]=='rank' and int(w[1])==n)
        verify(m,h,d,n,G)
        G=None
require(G is None and not dims)
print('ALL EXACT')

