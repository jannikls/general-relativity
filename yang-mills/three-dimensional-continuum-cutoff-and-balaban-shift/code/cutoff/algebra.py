"""Traceless eigenvalues, normalized Taylor coefficient, square-current checks."""
import sympy as sp
from collections import Counter
x,y,t,q=sp.symbols('x y t q', real=True)
for vals in [(x,-x),(x,y,-x-y)]:
    N=len(vals)
    a=sum(z**2 for z in vals)/(2*N)
    b=sum(z**4 for z in vals)/(24*N)
    assert sp.expand(b-N*a**2/12)==0
    assert sp.expand(sum((vals[i]-vals[j])**2 for i in range(N) for j in range(i))-2*N*N*a)==0
    print('SU',N,'quartic and root-difference identities exact')
assert sp.expand((4*q)**2-(16*q+8)*2*q/3-16*q*(q-1)/3)==0
for n in [1,2,4,8,16,32]:
    J=Counter()
    for j in range(n):
        J[j,0,0,0]+=1
        J[j,n,0,0]-=1
        J[n,j,0,1]+=1
        J[0,j,0,1]-=1
    assert sum(a*a for a in J.values())==4*n
    div=Counter()
    for e,v in J.items():
        p=e[:3];r=list(p);r[e[3]]+=1
        div[p]+=v;div[tuple(r)]-=v
    assert not any(div.values())
    cost=0
    for e,v in J.items():
        for i in range(3):
            for d in (-1,1):
                f=list(e);f[i]+=d;cost+=v*(v-J[tuple(f)])
    assert cost==(28 if n==1 else 16*n+8)
    print('square',n,'laplacian energy',cost)
