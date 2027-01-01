from exact import *
# Each elementary linearized curvature comes from p=e_i or e_i+e_j and
# an elementary symmetric h. They span by polarization of sectional curvature.
def riem_basis(D):
    basis={}
    idx=range(D)
    for i,j in combinations_with_replacement(idx,2):
        p=tuple(int(k==i or k==j) for k in idx)
        w=[wedge(p,unit(D,k)) for k in idx]
        for a,b in combinations_with_replacement(idx,2):
            R=acc(*[(1,outer(w[u],w[v])) for u,v in sym(a,b)])
            while R:
                lead=min(R)
                if lead not in basis:
                    basis[lead]=R
                    yield R
                    break
                x=basis[lead]
                R=acc((x[lead],R),(-R[lead],x))
def proj(D,R):
    r=cv(R)
    g={(i,i):sg(i) for i in range(D)}
    P=acc((2*(D-1),r[2]),(-r[0].get((),0),g))
    K=defaultdict(int)
    for (i,k),x in g.items():
        for (j,l),y in P.items():
            K[i,j,k,l]+=x*y
            K[j,i,l,k]+=x*y
            K[j,i,k,l]-=x*y
            K[i,j,l,k]-=x*y
    W=acc((2*(D-2)*(D-1),R),(-1,K))
    weyl(W)
    return W
def trcheck(S,B):
    return all(sum(row[i] for i,(a,b) in enumerate(S.pairs) if a==b)==0 for row in B)
for D in range(4,8):
    S=Slice(D,unit(D,0))
    n=0
    for R in riem_basis(D):
        n+=1
        H=S.h(R)
        assert zero(linear(H,X6))
        if D>4: assert trcheck(S,linear(H,Z(D)))
        L=S.h(proj(D,R))
        assert zero(linear(L,T1)) and zero(linear(L,T2))
    assert 12*n==D*D*(D*D-1)
    print(f"D{D}: {n} independent Riemanns. X6 zero. Projected Weyl T1,T2 zero.",'Z trace zero.' if D>4 else '',flush=True)
print('PASS spanning identities')
