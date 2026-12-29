from samples import *
import itertools
def audit(n):
    ctx.prec=128
    out=[]
    for row in path(n):
        B=readrow(row)
        if out:glue(out[-1],B)
        else:
            assert B[0]==0
            w,A=center(B,R(0))
            assert abs(A-4)+abs(B[7])*B[8]<B[9]
        out.append(B)
    assert out[-1][1]==end
    return [[x if isinstance(x,int) else [x.real.str(32),x.imag.str(32)] if isinstance(x,C) else x.str(32) for x in B] for B in out]
def unpack(rows):
    return [tuple(C(*x) if isinstance(x,list) else R(x) if isinstance(x,str) else x for x in b) for b in rows]
def joint(raw):
    T=list(map(unpack,raw))
    edges=sorted({x for path in T for b in path for x in b[:2]})
    assert list(map(len,T))==[100,100,100,101,125,267,263,175]
    assert len(edges)==958 and edges[0]==0 and edges[-1]==9990000000
    idx=[0]*8
    gaps=[]
    traces=[]
    for l,u in zip(edges,edges[1:]):
        s=span(R(l)/scale,R(u)/scale)
        Z=[]
        for i in range(8):
            if T[i][idx[i]][1]==l:idx[i]+=1
            b=T[i][idx[i]]
            assert b[0]<=l<u<=b[1]
            w,_=center(b,s)
            W=w+box(b[8]*b[10])
            assert W.real>0 and W.imag<0
            Z.append(W)
        for i,j in itertools.combinations(range(8),2):
            assert not Z[i].overlaps(Z[j]),(i,j,l)
        if l<100:
            assert all(W.real>R(".08") and W.real<R(".48") and W.imag>R("-1.80") and W.imag<R("-.04") for W in Z)
        if not l:
            assert all(Z[i].imag>Z[i+1].imag for i in range(7))
        if l<8950000000 or u>9010000000:assert abs(Z[5]-Z[6])>R(".067")
        gaps.append((abs(Z[5]-Z[6]).lower(),l,u))
        traces.append([l,u,*[v.str(16,more=True) for z in Z for v in (z.real,z.imag)],abs(Z[5]-Z[6]).str(16,more=True)])
    print('chains',list(map(len,T)),'common',len(gaps),'gap',min(gaps),flush=True)
    assert min(gaps)[0]>R(".06662")
    return traces
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(8) as p:joint(p.map(audit,range(8)))
