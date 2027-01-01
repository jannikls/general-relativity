"""Independent integer construction via traces on ordered tensor pairs. No imports from the package."""
if not __debug__: raise RuntimeError("Certification requires assertions.")
import json, math, sys
from itertools import combinations as choose, combinations_with_replacement as cwr, product, permutations
from collections import defaultdict
from fractions import Fraction as Q
def require(pred,*ctx):
    if not pred: raise ValueError(ctx)
def unique(items):
    o=dict(items)
    require(len(o)==len(items),'duplicate JSON key')
    return o
def eliminate(M,inverse=False):
    a=[[Q(x) for x in r]+([Q(i==j) for j in range(len(M))] if inverse else []) for i,r in enumerate(M)]
    k=0;det=1
    for j in range(len(M[0])):
        p=next((i for i in range(k,len(a)) if a[i][j]),None)
        if p is None:continue
        if p!=k: a[k],a[p]=a[p],a[k];det=-det
        d=a[k][j];det*=d
        a[k]=[x/d for x in a[k]]
        for i in range(len(a)):
            if i!=k and a[i][j]:
                c=a[i][j];a[i]=[x-c*y for x,y in zip(a[i],a[k])]
        k+=1
    if not inverse:return k,det if k==len(a) else 0
    require(k==len(a),'singular')
    return [r[k:] for r in a]
def multiply(a,b):
    return [[sum(x*y for x,y in zip(r,c) if x and y) for c in zip(*b)] for r in a]
def elementary(M):
    # Newton identities from power sums, independent of determinant interpolation.
    out=[Q(1)];t=[];P=M
    for j in range(1,len(M)+1):
        t.append(sum(r[i] for i,r in enumerate(P)))
        out.append(sum((-1)**i*x*y for i,(x,y) in enumerate(zip(t,out[::-1])))/Q(j))
        if j<len(M):P=multiply(P,M)
    while out[-1]==0:out.pop()
    return out
def plus(*terms):
    z=defaultdict(int)
    for k,H in terms:
        for i,h in H.items():z[i]+=h*k
    return {i:x for i,x in z.items() if x}
def sign(i):return 1 if i else -1
def dot(x,y):return sum(u*v*sign(i) for i,(u,v) in enumerate(zip(x,y)))
def sym(i,j):return {(i,j):1,(j,i):1}
def kul(h,b):
    # Kulkarni-Nomizu with negative sign.
    w=defaultdict(int)
    for (a,c),v in h.items():
        for (i,j),q in b.items():
            w[a,i,c,j]-=v*q; w[i,a,c,j]+=v*q; w[a,i,j,c]+=v*q; w[i,a,j,c]-=v*q
    return {k:x for k,x in w.items() if x}
def rows(a):
    t={}
    for (i,j),x in a.items(): t.setdefault(i,{})[j]=x
    return t
def trace3(a,b,c):
    if len(c)<len(a):a,b,c=c,a,b
    if len(b)<len(a):a,b,c=b,c,a
    r=0
    for i,ai in a.items():
        for j,x in ai.items():
            if j in b:
                for k,y in b[j].items():
                    if k in c:r+=x*y*c[k].get(i,0)
    return r
def trace2(a,b):
    return sum(x*b[j].get(i,0) for i,ai in a.items() for j,x in ai.items() if j in b)
class Curv:
    def __init__(self,w):
        self.w=w
        self.f=rows({((a,b),(c,d)):v*sign(c)*sign(d) for (a,b,c,d),v in w.items()})
        self.c=rows({((a,c),(b,d)):v*sign(b)*sign(d) for (a,b,c,d),v in w.items()})
        r=defaultdict(int)
        for (a,b,c,d),v in w.items():
            if a==c:r[b,d]+=sign(a)*v
        self.r={i:x for i,x in r.items() if x}
        self.s=sum(x*sign(i) for (i,j),x in self.r.items() if i==j)
        self.u={i:x*sign(i[0])*sign(i[1]) for i,x in self.r.items()}
        self.m=rows({(a,b):sign(b)*x for (a,b),x in self.r.items()})
        self.h=rows({((a,t),(b,t)):sign(b)*x for (a,b),x in self.r.items() for t in V})
        self.g=plus((1,self.r),(-Q(self.s,2),metric))
def sandwich(x,y,z):
    return sum(u*v*y.w.get((a,b,c,d),0) for (a,c),u in x.u.items() for (b,d),v in z.u.items())
def hessian(a,b,c):
    i=3*(trace3(a.f,b.f,c.f)+trace3(a.f,c.f,b.f))
    j=3*(trace3(a.c,b.c,c.c)+trace3(a.c,c.c,b.c))
    k=l=m=s=0
    for x,y,z in [(a,b,c),(b,c,a),(c,a,b)]:
        k+=2*sandwich(y,x,z)
        l+=2*x.s*trace2(y.f,z.f)
        m+=trace3(x.h,y.f,z.f)+trace3(x.h,z.f,y.f)
        s+=2*x.s*trace2(y.m,z.m)
    r=3*(trace3(a.m,b.m,c.m)+trace3(a.m,c.m,b.m))
    return (i,j,k,l,m,r,s,6*a.s*b.s*c.s)
def combos(q):
    i,j,k,l,m,r,s,t=q
    return (2*i+3*l-12*m,8*j+3*l-24*k,4*i-8*j+24*k+3*l-24*m+16*r-12*s+t,
            8*(D-4)*(2*D-3)*j+24*D*k+(9*D-24)*l+(D-2)*(48*r-24*m)+(48-36*D)*s+3*D*t)
def init(dim):
    global D,V,d,metric,pairs,N,rest,tilt,eye
    D=dim;V=range(D);d=D-2;metric={(i,i):sign(i) for i in V}
    pairs=list(cwr(range(1,D),2));N=range(len(pairs))
    rest=[1]+[0]*(D-1);tilt=[3,1,0,1]+[0]*(D-4)
    eye=[[int(i==j) for i in V] for j in V]
def matrix(f):return [[f(i,j) for j in N] for i in N]
def variations(p,q):
    b={(i,j):x*y for i,x in enumerate(p) for j,y in enumerate(q) if x*y}
    if p!=q:b=plus((1,b),(1,{(j,i):x for (i,j),x in b.items()}))
    return [Curv(kul(sym(i,j),b)) for i,j in pairs]
def ein(R):
    def val(i,j):
        x=-sum(R[j].g.get(k,0) for k in sym(*pairs[i]))
        require(x==int(x))
        return int(x)
    return matrix(val)
def wave(z,seed=0,orientation=1,der=None):
    screen=[i for i in V if i and i!=z]
    if der is None:
        m={}
        for i,x in enumerate(screen):
            for j,y in enumerate(screen):
                m[x,y]=(i+1 if i!=d-1 else -sum(range(d))) if i==j else ((seed*min(i,j)+3*max(i,j)+seed**2)%5-2 if seed else 0)
    else:m={(x,y):der[0].get((i,j,der[1]),0) for i,x in enumerate(screen) for j,y in enumerate(screen)}
    w=kul(m,{(0,0):1,(z,z):1,(0,z):-orientation,(z,0):-orientation})
    require(not Curv(w).r,'wave trace')
    return w
def harmonic():
    for key in cwr(range(d),3):
        if len(set(key))==1:continue
        t={p:1 for p in permutations(key)}
        for i in range(d):
            t[i,i,i]=-sum(t.get((i,j,j),0) for j in range(d) if i!=j)
        yield t
def profile(seed):
    return plus(*[(((k+2)**2*(seed+3)+7*(k+3)+seed**2)%17-8,u) for k,u in enumerate(harmonic())])
def gram(t):
    return [[sum(t.get((i,a,b),0)*t.get((j,a,b),0) for a,b in product(range(d),repeat=2)) for j in range(d)] for i in range(d)]
def jets(t,z):
    return {x:wave(z,der=(t,k)) for k,x in enumerate(i for i in range(1,D) if i!=z)}
def gradient(R,p,jets):
    b=matrix(lambda i,j:0)
    aux=matrix(lambda i,j:0);ll=matrix(lambda i,j:0)
    for a,w in jets.items():
        if not w:continue
        l=variations(p,eye[a]);u=Curv(w)
        for i,j in product(N,repeat=2):
            x,y,e,_=combos(hessian(u,l[i],R[j]))
            require(x%4==0,'gradient denominator')
            b[i][j]+=x//4
            aux[i][j]+=y;ll[i][j]+=e
    require(all(b[i][j]==-b[j][i] and 8*b[i][j]==aux[i][j] and not ll[i][j] for i,j in product(N,repeat=2)))
    return b
def frozen(R,w):
    a=Curv(w)
    def val(i,j):
        x,y,e,t=combos(hessian(a,R[i],R[j]))
        require(x==y==e==0,'Weyl kernel')
        return t
    return matrix(val)
def controls(A,k,unit=False):
    # Ordered indices in the alternating delta. Each undirected pair has 2 orientations.
    def weight(i,j):
        avail=[a for a in range(1,D) if a not in (i,j)]
        return k*sum(math.prod(1 if unit else ((a+b)**2+min(a,b)+4)%9-3 for a,b in zip(u[::2],u[1::2]))
                     for u in permutations(avail,2*k-2))
    def entry(i,j):
        if not A[i][j]:return 0
        a,b=sorted(set(pairs[i]+pairs[j]))
        return A[i][j]*weight(a,b)
    return matrix(entry)
def square(w,R):
    def perm(p):return (-1)**sum(x>y for x,y in choose(p,2))
    v=[0]*D
    for a,b,c,e,f in permutations(V):
        v[a]+=perm((a,b,c,e,f))*sum(sign(i)*sign(j)*w.get((b,c,i,j),0)*w.get((e,f,i,j),0) for i,j in product(V,repeat=2))
    v=[x//math.gcd(*v) for x in v]
    u={(a,b):sign(a)*sign(b)*sum(sign(i)*sign(j)*sign(k)*w.get((a,i,j,k),0)*w.get((b,i,j,k),0)
                    for i,j,k in product(V,repeat=3)) for a,b in product(V,repeat=2)}
    def build(B):
        vec=[sum(B[i]*x for i,x in r.g.items()) for r in R]
        require(any(vec),'zero square')
        return matrix(lambda i,j:int(vec[i]*vec[j]))
    print('primitive',v,'metric norm',dot(v,v))
    return build({(a,b):v[a]*v[b] for a,b in product(V,repeat=2)}),build(u)
def record(tag,A,B,k):
    name=str(D)+'_'+tag
    require(name not in rebuilt)
    require(all(A[i][j]==A[j][i] and B[i][j]==(-1)**k*B[j][i] for i,j in product(N,repeat=2)),name)
    rho=elementary(multiply(eliminate(A,True),B))
    rebuilt[name]=dict(A=A,B=B,step=k,ratio=[str(x) for x in rho])
    print(name,'rank B',eliminate(B)[0],'degree',len(rho)-1,'data',2*len(N)-2*D+k*(len(rho)-1),'leading',rho[-1])
    return rho
def pencils():
    full=profile(0);g=gram(full)
    print('D',D,'Gram rank and determinant',eliminate(g))
    for label,p in [('rest',rest),('tilt',tilt)]:
        R=variations(p,p);A=ein(R)
        first=gradient(R,p,jets(full,D-1))
        rho=record('one_'+label,A,first,1)
        z=Q((p[0]+p[-1])**4,dot(p,p))
        require(not any(rho[1::2]) and rho[::2]==[x*(-288*z)**i for i,x in enumerate(elementary(g))])
        print('inferred constant',-rho[2]/z/sum(g[i][i] for i in range(d)))
        if p==rest:
            small=next(harmonic())
            deg=len(record('rank_two',A,gradient(R,p,jets(small,D-1)),1))-1
            require(deg==2*eliminate(gram(small))[0])
        if D<5:continue
        other=gradient(R,p,jets(profile(1),1))
        record('two_'+label,A,matrix(lambda i,j:first[i][j]+other[i][j]),1)
        w=wave(D-1);y=wave(1,2)
        many=plus(*[(i,wave(i,i+1,(-1)**i)) for i in range(1,D)])
        if D==5:
            record('Z_equal_'+label,A,frozen(R,plus((1,w),(1,y))),2)
            v,u=square(many,R)
            record('vvG_'+label,A,v,2);record('U_G_'+label,A,u,2)
        if p!=rest:continue
        for tag,W in [('one',w),('two',plus((1,w),(3,y))),('many',many)]:
            B=frozen(R,W)
            require(all(not sum(row[i] for i,(a,b) in enumerate(pairs) if a==b) for row in B))
            record('Z_'+tag,A,B,2)
        gb=controls(A,2);ll=controls(A,3)
        print('cubic constant factor',controls(A,3,True)[0][-1],'anisotropic rank',eliminate(ll)[0])
        for tag,m,n in [('GR',0,0),('EGB',1,0),('EH_X6',0,1),('EGB_X6',1,1)]:
            record(tag,matrix(lambda i,j:10**6*A[i][j]+m*1000*gb[i][j]+n*ll[i][j]),matrix(lambda i,j:0),2)
if __name__=='__main__':
    rebuilt={}
    for dim in range(4,8):init(dim);pencils()
    require(len(rebuilt)==45)
    raw=json.dumps(rebuilt,sort_keys=True,separators=(',',':'))
    open('independent.json','w').write(raw)
    original=open('reference.json').read()
    db=json.loads(original,object_pairs_hook=unique)
    for name,obj in rebuilt.items():
        for key in obj:require(obj[key]==db[name][key],name,key)
    require(raw==original,'serialization')
    print('MATCH all 45 pencils bytewise including every ratio')
