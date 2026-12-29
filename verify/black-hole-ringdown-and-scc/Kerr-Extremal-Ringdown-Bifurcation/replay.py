"""Read-only replay of just the antecedent branch and EP tests."""
if not __debug__:raise RuntimeError('Assertions required')
import csv,sys,multiprocessing as mp
from pathlib import Path
assert sys.dont_write_bytecode
here=Path(__file__).resolve().parent
r=here/'inputs'/'kerr-real-axis-simplicity-excitation'
s=here/'inputs'/'kerr-qnm-as-extremal-ringdown'
mode=sys.argv[1]
sys.path.insert(0,str(r if mode=='17' else s))
if mode=='17':
    import cover
else:
    import chain,link,extremal
    from core import R,C,ctx,sector,box,span
    from itertools import combinations
def rows(p):
    with p.open() as f:return list(csv.reader(f))
def benchmark():
    """Check certified centers with the pinned Leaver recurrence and n=0 charts."""
    import json,points
    from fractions import Fraction
    centers=json.load(sys.stdin)
    sector[0]=2
    for spin,N,path in [('0',1600,r/'path0.csv'),('0.99',4000,r/'path0.csv'),
                        ('0.9999',14000,s/'path20.csv')]:
        ctx.prec=128
        index=Fraction(spin)*chain.scale
        assert index.denominator==1
        row=next(row for row in rows(path) if int(row[0])<=index<=int(row[1]))
        B=chain.readrow(row)
        ctx.prec=256
        a=R(spin)
        assert (a*chain.scale).contains(int(index))
        data=centers[spin]
        w,A=C(*data[:2]),C(*data[2:])
        points.prove((-2,2,2),[w,A,C(a)],N,0,ep=False,h='1e-22',rho='1e-8')
        v,H=chain.center(B,a)
        w+=box(R('1e-22'))
        A+=box(R('1e-22'))
        assert abs(w-v)<B[8] and abs(A-H-B[7]*(w-v))<B[9]
        print('Leaver 220 a='+spin,'root within 1e-22 of certified center, n=0 chart inclusion')
def bridge():
    link.path=lambda n:rows(s/f'path1{n}.csv')
    # use an explicit read path for the one relative lookup
    link.open=lambda p,*a:open(s/p,*a)
    link.bridge()
def paths(pool,m):
    ctx.prec=128
    sector[0]=m
    tracks=[rows(s/f'path{m}{n}.csv') for n in range(4*m)]
    jobs=[(m,row) for branch in tracks for row in branch]
    data=iter(pool.map(extremal.work,jobs,chunksize=3))
    T=[]
    for n,branch in enumerate(tracks):
        t=[]
        for row in branch:
            B=tuple(C(*x) if isinstance(x,list) else R(x) if isinstance(x,str) else x for x in next(data))
            if t:chain.glue(t[-1],B)
            elif m==2:
                anchor=rows(r/f'path{n}.csv')[-1]
                assert anchor==rows(s/'anchors.csv')[n]
                chain.glue(chain.readrow(anchor),B)
            else:
                assert B[0]==0
                w,A=chain.center(B,R(0))
                assert abs(A-4)+abs(B[7])*B[8]<B[9]
            t.append(B)
        assert t[-1][1]==9999000000
        T.append(t)
    edges=sorted({x for t in T for b in t for x in b[:2]})
    idx=[0]*len(T)
    for l,u in zip(edges,edges[1:]):
        a=span(R(l)/chain.scale,R(u)/chain.scale)
        Z=[]
        for n,t in enumerate(T):
            if t[idx[n]][1]==l:idx[n]+=1
            B=t[idx[n]]
            assert B[0]<=l<u<=B[1]
            W=chain.center(B,a)[0]+box(B[8]*B[10])
            assert W.real>0 and W.imag<0
            Z.append(W)
        for x,y in combinations(Z,2):assert not x.overlaps(y)
        if l==0:assert all(x.imag>y.imag for x,y in zip(Z,Z[1:]))
    if m==1:
        for i in [9900000000,9951310000,9970000000]:
            def at(n):
                b=next(b for b in T[n] if b[0]<=i<=b[1])
                w,A=chain.center(b,R(i)/chain.scale)
                if i!=9951310000:return w+box(b[8]*b[10])
                import points
                ctx.prec=256
                mode=(-2,2,1)
                Y=points.refine(mode,[w.mid(),A.mid(),C(R(i)/chain.scale)],2400,n,ep=False,steps=6)
                points.prove(mode,Y,5000,n,ep=False,h='1e-19',rho='1e-7')
                x,H=[v+box(R('1e-19')) for v in Y[:2]]
                assert abs(x-w)<b[8] and abs(H-A-b[7]*(x-w))<b[9]
                return x
            gap=abs(at(1)-at(2))
            print('m=1 pair gap',i,gap.str(6))
            assert (gap<R('.028') if i==9951310000 else gap>R('.035'))
    print('continuation m',m,len(jobs),'charts',len(edges)-1,'common cells')
if __name__=='__main__' and mode=='benchmark':
    benchmark()
elif __name__=='__main__':
    with mp.Pool(8) as pool:
        if mode=='17':cover.joint(pool.map(cover.audit,range(8)))
        else:
            bridge()
            for m in (1,2):paths(pool,m)
