if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Lindstedt expansion of Ric+3g with two real probe quadratures."""
__author__ = "Jannik Schilling"
from ring import *
from pathlib import Path

nu=Q(-3663,2240)
shear=Q(21,16)
def plus(h,k,f=1):
    return sym(lambda i,j:(h[i][j]+k[i][j]*f).compact())

def flip(h,r):
    return sym(lambda i,j:h[i][j]*((-1)**((i==0)+(j==0)+(r==2))))
def conv(n,k,r):
    for a in range(1,n):
        for j in range(-a,a+1,2):
            if abs(k-j)>n-a:continue
            yield (a,j,0),(n-a,k-j,r)
            if r:yield (a,j,r),(n-a,k-j,0)
def calc(H,B,t,h=empty,shift=nu,b=shear,c4=0):
    n,k,r=t
    m=2*int(bool(r))
    w=3*k
    terms=list(conv(*t))
    def drift(fields,i,j):
        def old(a,R):
            if (n-a,k,R) in fields: return fields[n-a,k,R][i][j]
            return O
        return old(2,r)*(shift*k)+(old(2,1)*b if r==2 else -old(4,2)*c4 if r==1 else O)
    dt=sym(lambda i,j:drift(H,i,j))
    gh=connection(h,w,m,[(h,G)]+[(H[a],B[d]) for a,d in terms])
    def add(l,i,j):
        return (gh[l][i][j]+inv[l]*((dt[j][l] if not i else O)+(dt[i][l] if not j else O)-(dt[i][j] if not l else O))*Q(1,2)).compact()
    gh=[sym(lambda i,j:add(l,i,j)) for l in I]
    e=ric(h,w,m,gh,[(G,gh),(gh,G)]+[(B[a],B[d]) for a,d in terms])
    def corr(i,j):
        f=drift({t:d[0] for t,d in B.items()},i,j)
        if j==0:
            f-=sum((drift({t:d[l] for t,d in B.items()},i,l) for l in I),O)
        return (e[i][j]+f).compact()
    return sym(corr),gh

def solve(t,e):
    n,k,r=t
    m=2*int(bool(r))
    pieces=decompose(e,m,2*n+2)
    h=empty
    for (p,l),rhs in sorted(pieces.items()):
        a=radial(p,l,3*k,rhs,31 if n==4 else 26,fourth=n==4)
        h=plus(h,rw(p,l,m,a))
    return h
def build(limit=3,probes=0,high=None):
    H,B={},{}
    for n in range(1,limit+1):
        for r in range(probes+1):
            for k in range(n%2,n+1,2):
                t=n,k,r
                e,_=calc(H,B,t)
                h=seed((('P',2,0,2*int(bool(r))),1)) if n==1 else solve(t,e)
                if high and n==k==3:
                    for a,v in high[r].items(): h=plus(h,seed(a),v)
                sympy_residual(e,lin(h,3*k,2*int(bool(r)))[0])
                for j,u in [(k,h),(-k,flip(h,r))]:
                    a=n,j,r
                    E,B[a]=calc(H,B,a,u)
                    zero(E)
                    H[a]=u
        print("order",n,"checked all ten equations on",3*(n+1),"signed records")
    return H,B
def shell(k,r):
    return [(('A' if l%2 else 'P',l,(3*k-1-l)//2,2*int(bool(r))),1)
            for l in range(2,3*k,1 if r else 2)]
@cache
def norm(a):
    w,m=freq(a)
    def val(t):return project(a,lin(seed(a),t,m)[0])
    return scalar((val(w-1)-val(w+1))/2)
def scalar(f):
    check(f.is_constant(),f)
    return f.leading_coefficient() if f else Q(0)
def project5(H,B,k,r):
    e,_=calc(H,B,(5,k,r))
    return {a:project(a,e)/norm(a) for a in shell(k,r)}
@cache
def response(m):
    from flint import fmpq_mat
    g,=shell(1,0)
    out=shell(3,m)
    cols=[]
    for a in out:
        e=third((g,conj(g),a))
        cols.append([scalar(project(d,e))/norm(d)-(3*nu if a==d else 0) for d in out])
    mat=fmpq_mat(cols).transpose()
    check(mat.det()!=0,'degenerate shell')
    for i,a in enumerate(out):
        for j,d in enumerate(out):check(norm(a)*mat[i,j]==norm(d)*mat[j,i],'symmetry')
    print('w9 m',2*m,'det',mat.det())
    return mat
def tune(H,B):
    from flint import fmpq_mat
    high={}
    for r in range(3):
        F=project5(H,B,3,r)
        y=[scalar(f) for f in F.values()]
        if r:
            g,=shell(1,0)
            for a,x in high[0].items():
                for i in [1,-1]:
                    e=third((a,(g[0],-i),(('P',2,0,2*i),i)))
                    for j,d in enumerate(F):
                        y[j]+=x*(i if r==2 else 1)*scalar(project(d,e))/norm(d)
        if r==2:
            y=[v-shear*high[1][a] for v,a in zip(y,F)]
        h=response(int(bool(r))).solve(fmpq_mat([[-v] for v in y]))
        high[r]={a:h[i,0] for i,a in enumerate(F)}
        check(all(high[r].values()),'missing w9 correction')
    return high
def save(H,path):
    with open(path,'w') as f:
        for (n,k,r),h in sorted(H.items()):
            if k<0:continue
            for i,j in pairs:
                u=h[i][j]
                if not u:continue
                print(n,k,r,i,j,u.a,u.b,u.d,len(u.p),file=f)
                for key,val in u.p.terms():print(*key,val,file=f)
def generate(root):
    H,B=build(4,2)
    high=tune(H,B)
    with (root/'homogeneous.tsv').open('w') as f:
        print("column","type","ell","n","m","coefficient",sep="\t",file=f)
        for r,row in high.items():
            for (a,sign),value in row.items():print(r,*a,value,sep="\t",file=f)
    H,B=build(4,2,high)
    save(H,root/'metric.dat')
    save({(k,a[0][1],r):seed(conj(a)) for k in (3,5) for r in range(2) for a in shell(k,r)},root/'tests.dat')
    return H,B
if __name__=='__main__':generate(Path('.'))
