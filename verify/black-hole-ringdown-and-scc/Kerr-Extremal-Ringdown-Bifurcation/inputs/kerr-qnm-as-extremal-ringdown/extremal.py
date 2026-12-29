from chain import *
import csv
from itertools import combinations
import points
def work(args):
    m,row=args
    sector[0]=m
    ctx.prec=128
    b=readrow(row)
    return [x if isinstance(x,int) else [x.real.str(36),x.imag.str(36)] if isinstance(x,C) else x.str(36) for x in b]
def angular_limit(m):
    sector[0]=m
    c=C(m)/2
    A=C(4 if m==1 else '0.54')
    ctx.cap=2
    for i in range(8):
        y=points.fraction(angular(c,S([A,1]),1),50,0,True)
        A=(A-y[0]/y[1]).mid()
    a=A.real
    e=R('1e-14')
    def G(x):
        D=angular(c,C(x),1)
        assert abs(D[2])+abs(D[3])/60+3*6<30
        return points.fraction(D,60,0,True,box(R('0.1'))).real
    assert G(a-e)>0 and G(a+e)<0
    A=span(a-e,a+e)
    assert A<5
    D=R(7*m*m-9)/4-A
    delta=D.sqrt() if m==2 else I*(-D).sqrt()
    print('critical angular',m,A.str(14),'delta',delta.str(14))
    return delta
def run(pool,m):
    ctx.prec=128
    delta=angular_limit(m)
    count=4*m
    anchors=list(csv.reader(open('anchors.csv')))
    rows=[list(csv.reader(open('path%d%d.csv'%(m,n)))) for n in range(count)]
    jobs=[(m,r) for branch in rows for r in branch]
    data=iter(pool.map(work,jobs,chunksize=3))
    T=[]
    start=0 if m==1 else 9990000000
    for n,branch in enumerate(rows):
        t=[]
        for row in branch:
            B=tuple(C(*x) if isinstance(x,list) else R(x) if isinstance(x,str) else x for x in next(data))
            if t:glue(t[-1],B)
            else:
                assert B[0]==start
                if m==2:glue(readrow(anchors[n]),B)
                else:
                    w,A=center(B,R(0))
                    assert abs(A-4)+abs(B[7])*B[8]<B[9]
            t.append(B)
        assert t[-1][1]==9999000000
        T.append(t)
    edges=sorted({x for t in T for b in t for x in b[:2]}|{9990000000,9998000000})
    idx=[0]*count
    gap=R(1)
    logs=[]
    dev=[R(0)]*count
    near=[R(0)]*count
    diag=[]
    with open('cells%d.csv'%m,'w') as stream:
        out=csv.writer(stream)
        for l,u in zip(edges,edges[1:]):
            s=span(R(l)/scale,R(u)/scale)
            Z=[]
            for n,t in enumerate(T):
                if t[idx[n]][1]==l:idx[n]+=1
                b=t[idx[n]]
                assert b[0]<=l<u<=b[1]
                W=center(b,s)[0]+box(b[8]*b[10])
                assert W.real>0 and W.imag<0
                Z.append(W)
                if l>=9990000000:
                    if m==2 and n==5:
                        assert W.real<R('.51') and -W.imag>R('.70')
                    elif m==1 and n<2:
                        assert -W.imag>R('.038')
                    else:
                        j=(n-int(n>5)) if m==2 else n-2
                        p=(m-2*W)/(1-s*s).sqrt()
                        error=p-delta-I*(R(j)+R('0.5'))
                        dev[n]=max(dev[n],abs(error).upper())
                        if l>=9998000000:near[n]=max(near[n],abs(error).upper())
                        if u==9999000000:diag.append((n,p.str(5)))
            if l==0:assert all(Z[i].imag>Z[i+1].imag for i in range(count-1))
            for w,v in combinations(Z,2):
                assert not w.overlaps(v),(l,w,v)
                gap=min(gap,abs(w-v).lower())
            if m==1 and l>=9998000000:
                assert -Z[2].imag<R('.026') and -Z[3].imag<R('.036')
            out.writerow([l,u,*[v.str(17,more=True) for z in Z for v in (z.real,z.imag)]])
    print(m,len(jobs),'charts',len(edges)-1,'cells gap>',gap.str(6),'deviation',[x.str(4) for x in dev],[x.str(4) for x in near],diag,flush=True)
