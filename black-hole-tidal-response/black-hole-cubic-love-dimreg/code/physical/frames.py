"""Polynomial certificates for the angular derivative. Samples propose coordinates
only. Acceptance requires polynomial equations, a full minor at zero and the
correct dimension from that same constraint system at zero."""
import closed as C
from flint import fmpq_poly as P, fmpq as Q, fmpq_mat as M
from functools import cache
h=P([0,1])
def coord(Y):
    if not any(Y):return P([]),P([1])
    d,a,b=C.ratinterp(nodes,Y)
    assert b[0]
    return a,b
nodes=[Q(3*j+1,3) for j in range(13)]
@cache
def frame(s,J,m):
    sample=[C.basis(s,J,m,t) for t in nodes]
    n=len(C.basis(s,J,m,Q(0)))
    assert all(len(B)==n for B in sample)
    un=C.space(s,J,m)
    out=[]; cols=[]
    for j in range(n):
        co=[coord([B[j].get(u,{}).get(k,Q(0)) for B in sample]) for u,k in un]
        den=P([1])
        for a,b in co:den=den*(b//b.gcd(den))
        F={}; row=[]
        for (u,k),(a,b) in zip(un,co):
            v=a*(den//b)
            if v:F.setdefault(u,{})[k]=v
            row.append(v[0])
        assert all(not any(q.values()) for q in C.conds(s,J,F,h))
        cols.append(row);out.append(F)
    assert M(cols).rank()==n
    return out
def null(A):
    R,r=A.rref(); piv=[next(i for i in range(A.ncols()) if R[j,i]) for j in range(r)]
    return [[Q(int(k==i)) if k not in piv else -R[piv.index(k),i] for k in range(A.ncols())]
            for i in range(A.ncols()) if i not in piv]
@cache
def moment(a,r,e):
    from math import factorial
    num=factorial(a)*C.rf(Q(1,2),r)*C.rf(h/2,e)
    den=C.rf((3+h)/2,a+r+e)
    return num,den
def avg(q,t):
    assert t==h
    result=P([])
    for (a,b,c,e),v in q.items():
        if a!=b or c%2:continue
        n,d=moment(a,c//2,e)
        d=P([d]) if isinstance(d,Q) else d
        v=v*n
        if isinstance(v,(int,Q)):v=P([v])
        result+=P([v[0]/d[0],(v[1]*d[0]-v[0]*d[1])/d[0]**2])
    return result
@cache
def angular(s,J,m):
    A=frame(s,J,m);B=frame(s,J,-m)
    G=[C.inner(s,a,b,h) for a in A for b in B];n=len(A)
    g=M(n,n,[x[0] for x in G]);gp=M(n,n,[x[1] for x in G])
    assert g.rank()==int(s!='T')
    if g.rank()==n:return None
    l,r=M(null(g.transpose())),M(null(g))
    return l,r,(l*gp*r.transpose()).inv()
def slope(s,J,a,b,c,d):
    m=a[2]+b[2];Ar=angular(s,J,m)
    if Ar is None:return Q(0)
    L,R,K=Ar
    u=[C.vertex(s,J,a,b,h,t) for t in frame(s,J,-m)]
    v=[C.vertex(s,J,c,d,h,t) for t in frame(s,J,m)]
    assert all(x[0]==0 for x in u+v)
    return (M([[x[1] for x in u]])*R.transpose()*K*L*M([[x[1]] for x in v]))[0,0]
def certify(legs):
    av,k=C.avg,C.Kp
    try:
        C.avg=avg;C.Kp=slope
        return C.shadow(legs,True)
    finally:C.avg=av;C.Kp=k
if __name__=='__main__':
    from pathlib import Path
    import json
    for line in Path('rows').read_text().splitlines():
        legs=C.parse(line)
        o,details=certify(legs)
        assert (o,details)==C.shadow(legs,True)
        print(json.dumps(dict(legs=line,**{k:str(v) for k,v in o.items()},terms=[[i,s,j,str(v)] for i,s,j,v in details])),flush=True)
