if not __debug__:
    raise SystemExit('Refusing optimized Python (-O/-OO). Assertions are required.')
"""Explicit fifth fields. Prescribe a primitive, then solve the polynomial remainder."""
from geon_o4_bg import *
def nextcalc(H,B,t,h=empty,shift=nu,b=shear,c4=0):
    n,k,r=t
    m=2*int(bool(r))
    w=3*k
    terms=list(conv(*t))
    def drift(fields,i,j):
        def old(a,R):
            if (n-a,k,R) in fields: return fields[n-a,k,R][i][j]
            return O
        return old(4,r)*W*k+(old(4,1)*B4 if r==2 else O)+old(2,r)*(shift*k)+(old(2,1)*b if r==2 else -old(4,2)*c4 if r==1 else O)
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

coeff={key:Q(a)*one+Q(b)*P for key,a,b in [r.split() for r in Path('coefficients.tsv').read_text().splitlines()[1:]]}
W,B4,C4=[coeff[key] for key in ['omega4','b4','c4']]
def restore():
    H,B={},{}
    with open('metric.dat') as f:
        for line in f:
            n,k,r,i,j,a,b,v,l=map(int,line.split())
            p=R.from_dict({tuple(map(int,t[:4])):Q(t[4]) for t in (next(f).split() for _ in range(l))})
            if (n,k,r) not in H:H[n,k,r]=sym(lambda i,j:O)
            put(H[n,k,r],i,j,F(p,a,b,v))
    for n,k,r in list(H):
        if k:H[n,-k,r]=flip(H[n,k,r],r)
    for t,h in sorted(H.items()):
        e,B[t]=calc(H,B,t,h)
        zero(e)
    return H,B
def fifth_radial(pol,l,w,rhs,K=36):
    polar=pol=='P'
    fields=([0,1,2,3] if l>=2 else ([0,1,2] if l else ([1,2] if w else [0,1]))) if polar else ([0,1] if l>=2 else [0])
    cols=[]
    for j in fields:
        op=operator(pol,l,w,j)
        # Regular and irregular solutions, including arctan(r) tails
        offset=([0,0,1,2] if polar else [1,2])[j]

        extra=max(0,10-l+l%2)
        a=-l+offset-extra
        for z,y in ([(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)]):
            for k in range(0,K+l+extra+1):
                f=F(Z**z*P**y,a,k)
                cols.append((j,f,apply(op,f),series(k,z,l+extra//2)))
    rows={}
    n=len(cols)
    for i,src in enumerate(rhs):
        fs=[r[i] for j,f,r,t in cols]+[-src]
        live=[f for f in fs if f]
        if not live: continue
        a=min(f.a for f in live)
        b=min(f.b for f in live)
        for ix,f in enumerate(fs):
            if f:
                for key,val in f.lift(a,b,0).terms():
                    rows.setdefault((i,key),{})[ix]=val
    for ix,(j,f,_,t) in enumerate(cols):
        (_,_,z,y),=list(f.p.monoms())
        if f.b==0:
            rows.setdefault(('wall',j,z%2,y+z//2),{})[ix]=Q(1,4**(z//2))
        for k,r in enumerate(t):
            if r: rows.setdefault(('centre',j,k,y),{})[ix]=r
    x=sparse_solve(rows,n)
    check(x is not None,'no solution',pol,l,w,K)
    h=[O]*(4 if polar else 2)
    for b,(j,f,_,_) in zip(x,cols):
        if b: h[j]+=b*f
    # Smooth polar spatial metric requires Hxx - K/s² = O(s^(l+2)).
    if polar:
        f=(h[1]-si*si*h[3]).compact()
        if f and f.a<l+2:
            n=(l+2-f.a)//2
            coeffs=[Q(0)]*(2*n)
            for (k,u,z,y),val in f.p.terms():
                for j,t in enumerate(series(k+f.b,z,n)):
                    coeffs[j+y*n]+=t*val
            check(not any(coeffs),'centre anisotropy',l,w,coeffs)
    return [f.compact() for f in h]
def primitive(r):
    # Coefficients in order c^8 z^3, c^7 z^2, c^5, c^2, c, 1, all times s^-5.
    row = [
        [50874723,30748329,463384233,1017488547,154461411],
        [51467643,31209489,470894553,1034024427,156964851],
        [47830743,28380789,424827153,932595327,141609051]][r]
    a,b,d,e,f=row
    poly=(Q(10935,128)*C**8*Z**3-Q(a,98560)*C**7*Z**2+
          Q(b,35200)*C**5-Q(d,246400)*C**2+Q(e,492800)*C-Q(f,246400)*one)
    jets=[sum(val*series(k,z,3)[j] for (k,u,z,p),val in poly.terms()) for j in range(3)]
    check(not any(jets),'singular primitive',jets)
    return F(poly,-5)

def product_residual(w,m,d):
    # L(U h) with U'=d. The undifferentiated U multiplies Lh=0.
    f=s*s*s
    g=s*c*(-9+3*si*si)*f+c*c*f.dx()
    h=rw('P',2,m,[-g,g,w*(s*c*f.dx()+c*c*f),s*s*(3*c*si*f+f.dx())])
    zero(lin(h,w,m)[0])
    x=F(Z,1)
    first=lin(sym(lambda i,j:x*h[i][j]),w,m)[0]
    second=lin(sym(lambda i,j:x*x*h[i][j]),w,m)[0]
    return sym(lambda i,j:(d*first[i][j]+d.dx()*(second[i][j]*Q(1,2)-x*first[i][j])).compact())

def source(H,B,k,r,h=empty):
    e=nextcalc(H,B,(5,k,r),h,c4=C4)[0]
    if abs(k)==1:
        sign=-1 if k<0 and r==2 else 1
        e=plus(e,product_residual(3*k,2*int(bool(r)),primitive(r)),sign)
    return e

def sector(arg):
    k,r=arg
    H,B=restore()
    m=2*int(bool(r))
    e=source(H,B,k,r)
    pieces=decompose(e,m,12)
    h=empty
    for (p,l),rhs in sorted(pieces.items()):
        h=plus(h,rw(p,l,m,fifth_radial(p,l,3*k,rhs)))
    zero(source(H,B,k,r,h))
    zero(source(H,B,-k,r,flip(h,r)))
    print('fifth',k,r,'multipoles',len(pieces),'both signs x ten equations PASS',flush=True)
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as td:
        file=Path(td)/'piece'
        save({(5,k,r):h},file)
        return file.read_bytes()

if __name__=='__main__':
    import os,multiprocessing as mp
    with mp.get_context('fork').Pool(min(9,int(os.getenv('WORKERS','6')))) as pool:
        H=list(pool.map(sector,[(k,r) for k in (1,3,5) for r in range(3)]))
    Path('fifth.dat').write_bytes(b''.join(H))
    print('Polynomial remainder written. Add the three primitives specified by primitive(r).')
