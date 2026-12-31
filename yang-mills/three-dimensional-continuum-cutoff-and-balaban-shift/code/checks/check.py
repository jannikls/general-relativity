"""Independent checks. No target code imports. Run in directory containing cases.dat,
soft.dat and intervals.tsv (or logs/intervals.tsv). python-flint 0.9.0."""
from collections import defaultdict, Counter
from itertools import combinations, product, permutations
from math import prod, isqrt
from pathlib import Path
import flint
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as Polynomial, arb, ctx
assert __debug__
table=Path('intervals.tsv')
if not table.exists(): table=Path('logs/intervals.tsv')
reference=dict(line.split('\t') for line in table.read_text().splitlines())
assert len(reference)==108
def agree(tag,x):
    assert x.is_finite() and x.rad()<arb(2)**(-ctx.prec+45)
    assert x.overlaps(arb(reference[tag])),(tag,x,reference[tag])
def magnetic():
    # Laurent polynomials in exp(ix), with sin terms represented by i*sin.
    def cos(j):return {j:Q(1,2),-j:Q(1,2)}
    def deriv(p):return {j:c*j for j,c in p.items()} # (1/i) d/dx
    def add(*ps):
        z=defaultdict(Q)
        for p in ps:
            for j,c in p.items(): z[j]+=c
        return z
    def mul(*ps):
        z={0:Q(1)}
        for p in ps:
            s=defaultdict(Q)
            for i,a in z.items():
                for j,b in p.items(): s[i+j]+=a*b
            z=s
        return z
    A=add(mul({0:5},cos(1)),mul({0:2},cos(3)))
    for a,b,target in [(1,0,Q(4367,8)),(0,1,Q(17231,32)),(1,-1,Q(-341,32))]:
        w=add({0:a},mul({0:b},cos(2)))
        D=add(deriv(deriv(w)),mul(w,A,A))
        value=mul(D,D)[0]-mul(w,w,deriv(A),deriv(A))[0]-4*mul(w,deriv(w),A,deriv(A))[0]
        cost=mul(w,w,A,A)[0]-mul(deriv(w),deriv(w))[0]
        assert value==target
        if b==-1: assert cost==Q(15,4)
        print('Fourier constant',a,b,value,cost)
def radial(N):
    # Alternant expansion checks Laplacian coefficientwise, including cross
    # derivatives from orthogonal projection to the traceless subspace.
    lap=Counter()
    for p in permutations(range(N)):
        sign=(-1)**sum(p[i]>p[j] for i,j in combinations(range(N),2))
        for i,j in product(range(N),repeat=2):
            c=p[i]*(p[j]-(i==j))
            if c:
                key=tuple(v-(h==i)-(h==j) for h,v in enumerate(p))
                lap[key]+=sign*c*(N*(i==j)-1)
    assert all(v==0 for v in lap.values())
    # Expand product of sinh differences independently as exponential sums.
    terms=Counter({(0,)*N:1})
    for i,j in combinations(range(N),2):
        new=Counter()
        for v,c in terms.items():
            for s in (-1,1):
                new[tuple(a+s*((h==i)-(h==j)) for h,a in enumerate(v))]+=s*c
        terms=new
    support={v for v,c in terms.items() if c}
    assert support==set(permutations(range(1-N,N,2)))
    assert {sum(i*i for i in v) for v in support}=={N*(N*N-1)//3}
    print('Vandermonde projected Laplacian zero N',N,'surviving exponents',len(support),'eigenvalue / eta^2',N*(N*N-1)//3)
def strip():
    for m in (1,2,3,4,8,16,32):
        # characteristic polynomial of stiffness from differences and endpoint rows
        L=M(m,m)
        for j in range(1,m):
            L[j,j]+=1; L[j-1,j-1]+=1; L[j-1,j]-=1; L[j,j-1]-=1
        L[0,0]+=2; L[m-1,m-1]+=2
        # det(x-L)=(x-4) U_{m-1}((x-2)/2)
        u,v=Polynomial([]),Polynomial([1])
        for _ in range(m-1): u,v=v,Polynomial([-2,1])*v-u
        assert L.charpoly()==Polynomial([-4,1])*v
    print('Exact endpoint stiffness characteristic polynomials OK, m=1,2,3,4,8,16,32')
    pi=arb.pi()
    for N,target,ends in [(2,'0.824281755',[(80198,84229),(82028,82777),(82362,82488)]),
                          (3,'1.089057542',[(98099,119005),(106822,110904),(108552,109248)])]:
        a=N/(2*pi)
        for m,(left,right) in zip((32,256,2048),ends):
            h=Q(12,m); e2=h/96
            delta=2*a*N*e2/3
            assert 0<delta<a*a
            E=arb(0)
            for j in range(m,0,-1):
                k2=(2-2*arb.cos_pi_fmpq(Q(j,m)))/h**2
                upper=(a*a+k2).sqrt(); lower=(a*a+k2-delta).sqrt()
                E+=delta/(upper+lower)
            E*=(N*N-1); E/=2
            assert 0<E<(N*N-1)*delta*24/16*sum(Q(1,j) for j in range(1,m+1))
            lo,hi=2*lower-E,2*upper+E
            key=f'SU{N}.strip.{m}.'
            agree(key+'lower',lo); agree(key+'upper',hi)
            assert lo*100000>left and hi*100000<right
            print(ctx.prec,key,'E',E.str(18),'bracket',lo.str(19),hi.str(19))
        limit=((N/pi)**2+(pi/6)**2).sqrt()
        agree(f'SU{N}.strip.limit',limit)
        assert abs(limit-arb(target))<arb('5e-10')
        print('SU',N,'limit',limit.str(35))
# Number sites by 4*x+2*y+z. Delete the parent edge of each nonzero
# vertex and the three second halves of the straight paths.
axes=(4,2,1)
tree={(v^(v&-v),v&-v) for v in range(1,8)}
pinned={(i,i) for i in axes}
free=sorted(set(product(range(8),axes))-tree-pinned,key=lambda x:(x[0],-x[1]))
assert len(free)==14
def faces():
    for v in range(8):
        for i,j in combinations(axes,2):
            face=[]
            for jump,axis,s in [(0,i,1),(i,j,1),(j,i,-1),(0,j,-1)]:
                edge=(v^jump,axis)
                u=tuple(int(jump==a and v&a!=0) for a in axes)
                face.append((free.index(edge) if edge in free else -1,u,int(edge==(2,2)),s))
            yield face
rows=list(faces())
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def diff(u,v):return tuple(x-y for x,y in zip(u,v))
def arc(y,j,k):
    # Sum of signed phases between the insertion slots, traversing cyclically.
    # Slots in the ordered product are 0,1,3,4. Self-insertion handled separately.
    l,r=(0,1,3,4)[j],(0,1,3,4)[k]
    if j>k:r+=4
    return sum((y[h%4] for h in range(l,r)),y[0]*0)
def determinant():
    for j in range(3):assert len({a for row in rows for a,u,_,_ in row if a>=0 and u[j]})==3
    # Recover all 343 coefficients by tensor interpolation instead of assuming orbits.
    grid=range(1,8)
    def value(z):
        A,B=M(24,14),M(24,14)
        for h,row in enumerate(rows):
            for a,u,_,s in row:
                if a<0:continue
                t=prod(x**k for x,k in zip(z,u))
                A[h,a]+=s*t; B[h,a]+=Q(s,t)
        return (B.transpose()*A).det()
    vals={z:value(z) for z in product(grid,repeat=3)}
    inv=M([[Q(x)**i for i in range(-3,4)] for x in grid]).inv()
    for _ in range(3):
        data={}
        for suffix in {k[1:] for k in vals}:
            vec=inv*M(7,1,[vals[(x,)+suffix] for x in grid])
            for i,c in enumerate(vec.entries()):data[suffix+(i-3,)]=c
        vals=data
    coeff={k:int(c) for k,c in vals.items() if c}
    assert all(coeff.get(k,0)==v for k,v in vals.items())
    stated={'000':1227072,'100':-157372,'110':4336,'111':1677,'200':6232,'210':336,'211':-6,
            '220':4,'221':-2,'300':-60,'310':-2,'311':1}
    for k,c in vals.items():
        assert c==stated.get(''.join(map(str,sorted(map(abs,k),reverse=True))),0)
    d0=sum(coeff.values()); assert d0==393216
    r=Q(14,5)
    for j in range(3):
        assert sum(k[j]**2*c for k,c in coeff.items() if c>0)==111616<314744
        L=d0-sum(abs(c)*((r**k[j]+r**-k[j])/2-1) for k,c in coeff.items())
        assert L==Q(5773540071,42875)
    bound=(6*(2**20/L)**4/(r**32-1))**2*sum(r**(2*i) for i in range(-14,15))
    assert bound*4000**2<1
    print('343 determinant evaluations, recovered',len(coeff),'nonzero coefficients, 12 orbits',stated)
    print('d(1)',d0,'annulus',L,'alias factor squared * 4000^2',float(bound*4000**2))
def finite():
    # Q(i) as 2 by 2 real blocks. This avoids inversion of any large real-space
    # matrix and requires neither tolerance nor numerical roots.
    unit=(M([[1,0],[0,1]]),M([[0,-1],[1,0]]))
    def root(k,u):
        h=dot(k,u)%4
        return unit[h%2]*(-1 if h>1 else 1)
    def put(A,a,b,X):
        for i,j in product(range(2),repeat=2):A[2*a+i,2*b+j]+=X[i,j]
    def incidence(k):
        A,B=M(48,28),M(48,2)
        for r,row in enumerate(rows):
            for a,u,w,s in row:
                if a>=0: put(A,r,a,root(k,u)*s)
                elif w: put(B,r,0,root(k,u)*s)
        return A,B
    def tr(A):return sum(A[i,i] for i in range(A.nrows()))/2
    inputs=iter(Path('cases.dat').read_text().splitlines())
    names='111_flat 222_flat 222_pi 222_diag 422_half 422_pi 442_half 444_half'.split()
    for name in names:
        dims,mode=name.split('_'); L=tuple(map(int,dims)); V=prod(L)
        q={'flat':(0,0,0),'pi':(2,0,0),'half':(1,0,0),'diag':(2,0,2)}[mode]
        line=next(inputs).split()
        assert line[:3]==[name,str(14*V),str(24*V)]
        # Reconstruct the stored real-space input including all prescribed entries.
        coords=list(product(*(range(2*l) for l in L)))
        def parity(x):return dot([t%2 for t in x],axes)
        ids={(x,i):n for n,(x,i) in enumerate((x,i) for x in coords for i in axes if (parity(x),i) in free)}
        for x in coords:
            for row in rows[3*parity(x):3*parity(x)+3]:
                vals=[]
                for a,u,w,s in row:
                    cell=tuple((t//2+h)%l for t,h,l in zip(x,u,L))
                    if a>=0:
                        v,i=free[a]; site=tuple(2*t+int(v&mask!=0) for t,mask in zip(cell,axes))
                        vals.extend([ids[site,i],0])
                    else: vals.extend([-1,w*(1,0,-1,0)[dot(q,cell)%4]])
                assert list(map(int,next(inputs).split()))==vals
        A,B=incidence(q)
        y=(A.transpose()*A).solve(-A.transpose()*B)
        curl=A*y+B
        momenta=list(product(*(range(0,4,4//l) for l in L)))
        P={}; det=1
        for k in momenta:
            U=incidence(k)[0]; K=U.transpose()*U
            d=K.det(); t=isqrt(int(d)); assert t*t==d and t>0
            P[k]=K.inv();det*=t
        tc=zc=Q(0)
        for k in momenta:
            kp=tuple((i+j)%4 for i,j in zip(k,q))
            H=P[k]; J=P[kp]
            D,C,E=M(28,28),M(28,28),M(28,28)
            for r,row in enumerate(rows):
                def link(a,u,w,s):
                    b=M([[y[2*a+i,j] for j in range(2)] for i in range(2)]) if a>=0 else unit[0]*w
                    return root(q,u)*b*s
                v=[link(*item) for item in row]; f=sum(v,M(2,2))
                for j,(a,u,_,s) in enumerate(row):
                    if a<0: continue
                    for l,(b,o,_,h) in enumerate(row):
                        if b<0:continue
                        g=root(k,diff(o,u))*(s*h)
                        X=f/2 if l==j else f/2-arc(v,j,l)
                        if j!=l:put(D,a,b,g*root(q,u).transpose()*X)
                        put(C,a,b,g*tr(f.transpose()*f)); put(E,a,b,g*tr(X.transpose()*X))
            tc+=tr(H*C); zc-=tr(H*(E+D.transpose()*J*D))
        mult=Q(1,2) if mode=='half' else Q(1)
        tc*=mult;zc*=mult
        T=tr(curl.transpose()*curl)*V*mult
        W=V*mult*sum((0,2,4,2)[j] for j in q)
        cert=[T,tc,zc,det,W]+[(N*N*zc-Q(N*N-2,4)*tc)/(W or V) for N in (2,3)]
        assert list(map(Q,line[3:]))==cert,(name,cert)
        print(name,'exact Q(i) tree C Z det W SU2 SU3',*cert)
    assert next(inputs,None)==None
if __name__=='__main__':
    print('python-flint',flint.__version__,'FLINT',flint.__FLINT_VERSION__)
    magnetic()
    for n in (2,3):radial(n)
    for bits in (256,512):
        ctx.prec=bits;strip()
    determinant();finite()
    print('PASS')
