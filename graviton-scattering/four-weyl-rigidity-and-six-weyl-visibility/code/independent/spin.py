"""Independent primitives. No package imports."""
from itertools import permutations, product, combinations
from functools import cache
from math import prod
from collections import defaultdict
from flint import fmpz_mat
def require(ok,*detail):
    if not ok: raise ArithmeticError(detail)
def rank(rows):
    return fmpz_mat(rows).rank() if rows else 0
def wedge(a,b):
    return a[0]*b[1]-b[0]*a[1]
def mom(leg):
    return [l*t for l in leg[0] for t in leg[1]]
def shell(soft,t,z=0):
    # Solve [L_h L_k] [T_h ; T_k] = -S by Cramer's rule, unit determinant.
    l=(1,z); r=(t,1+t*z)
    u=tuple(-sum(wedge(a,r)*b[j] for a,b in soft) for j in range(2))
    v=tuple(-sum(wedge(l,a)*b[j] for a,b in soft) for j in range(2))
    return [(l,u),(r,v),*soft]
def shift(h):
    return 2*h[0]-2*h[1]
def validate(P):
    V=[mom(s) for s in P]
    require(all(wedge(v[:2],v[2:])==0 for v in V) and not any(map(sum,zip(*V))),V)
def graph_degree(g,n,b,w):
    require(len(g)==w,g)
    s=[0]*n
    for side,i,j in g:
        require(side in (0,1) and 0<=i<j<n,g)
        for u in (i,j): s[u]+=1-2*side
    require(s==[4]*(n-b)+[-4]*b,s)
@cache
def routes(h):
    # Assign slots to labelled legs. Reversals are evaluated with oriented brackets.
    a,b=([i for i,t in enumerate(h) if t==sign] for sign in [1,-1])
    return [p+q for p in permutations(a) for q in permutations(b)]
def graphsum(P,h,g):
    W=[[[wedge(x[j],y[j]) for y in P] for x in P] for j in [0,1]]
    return sum(prod(W[s][p[i]][p[j]] for s,i,j in g) for p in routes(tuple(h)))
def matrix(M):
    rows=M["matrix"]
    require(len(rows)==len(M["columns"])==len(M["keys"]),M)
    if rows: require(int(fmpz_mat(rows).det())==M['det']!=0,M)
