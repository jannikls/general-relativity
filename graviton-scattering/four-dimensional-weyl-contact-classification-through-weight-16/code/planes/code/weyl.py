"""Two noncommuting Weyl pairs plus varying time. Coefficients in Z[x,y,t]."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from collections import defaultdict
from math import comb,perm
from random import Random
r=Random(1151)
def clean(A):return {k:v for k,v in A.items() if v}
def add(*ops):
    d=defaultdict(int)
    for A in ops:
        for i,v in A.items():d[i]+=v
    return clean(d)
def scale(A,c):return clean({k:v*c for k,v in A.items()})
def mul(A,B):
    C=defaultdict(int)
    for (a,b,t,i,j),u in A.items():
        for (c,d,s,k,l),v in B.items():
            for f in range(min(c,i)+1):
                for g in range(min(d,j)+1):
                    C[a+c-f,b+d-g,t+s,i+k-f,j+l-g]+=u*v*comb(i,f)*perm(c,f)*comb(j,g)*perm(d,g)
    return clean(C)
def adj(A):
    return add(*(mul({(0,0,0,i,j):(-1)**(i+j)},{(a,b,t,0,0):u}) for (a,b,t,i,j),u in A.items()))
def dt(A):return {(a,b,t-1,i,j):t*u for (a,b,t,i,j),u in A.items() if t}
def op(n):
    return clean({(r.randrange(3),r.randrange(3),r.randrange(3),i,r.randrange(3)):r.choice([-3,-2,-1,1,2,3])
              for i in range(n+1) for _ in range(2)})
def ordx(A):return max((i for a,b,t,i,j in A),default=-999)
def part(A,n):return {(a,b,t,0,j):u for (a,b,t,i,j),u in A.items() if i==n}
L={(0,0,0,2,0):1,(0,0,0,0,2):1}
def T(row):
    a,b=row
    return add(dt(a),mul(b,L)),add(dt(b),a)
def J(row,col):
    a,b=row;u,v=col
    return add(mul(a,adj(v)),scale(mul(b,adj(u)),-1))
ties=noncomm=0
for test in range(384):
    X=[(op(r.randrange(4)),op(r.randrange(4))) for _ in range(2)]
    a,b=X[0]
    assert adj(mul(a,b))==mul(adj(b),adj(a))
    noncomm+=mul(a,b)!=mul(b,a)
    assert dt(J(*X))==add(J(T(X[0]),X[1]),J(X[0],T(X[1])))
    E=add(*(J(u,T(u)) for u in X))
    i=max(ordx(a) for a,b in X);j=max(ordx(b) for a,b in X)+1
    ties+=i==j
    k=max(i,j)
    assert ordx(E)==2*k
    terms=[part(u,k-offset) for pair in X for offset,u in enumerate(pair)]
    assert part(E,2*k)==scale(add(*(mul(u,adj(u)) for u in terms)),(-1)**k)
    assert any(terms)
print("energy + conservation + star + principal coefficient: 384/384; ties",ties,"noncommuting",noncomm)
u=(op(2),op(1))
assert J(u,T(u)) and not add(J(u,T(u)),scale(J(u,T(u)),-1))
print("opposite-sign duplicate cancels")
# Explicit noncentral time dependent polynomial shear q' = q + B p
# J(q',q') may have high order. Recover q and verify by evaluating on the two data.
ident={(0,0,0,0,0):1}
for k in range(1,10):
    B=op(k);Q=(ident,B);P=({},ident)
    q=tuple(add(x,scale(mul(B,y),-1)) for x,y in zip(Q,P))
    assert q==(ident,{}) and T(q)==P and T(P)==(L,{})
    assert J(Q,Q)==add(adj(B),scale(B,-1))
    print("shear",k,"raw Jxx order",ordx(J(Q,Q)),"restored",ordx(J(q,P)))
print("COMPLETE")
