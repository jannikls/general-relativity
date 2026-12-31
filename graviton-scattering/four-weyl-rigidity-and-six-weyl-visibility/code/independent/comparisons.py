"""Fresh lower bounds for the auxiliary static and single-beam ranks."""
from spin import *
import json
from pathlib import Path
from random import Random
rng=Random(723147)
def v(): return (rng.choice([-3,-1,1,2,4]),rng.randint(-4,4))
def load(w,n):
    out=[]
    for b in range(n//2+1):
        for g in json.loads(Path(f'evidence/block_{w}_{n}_{b}.json').read_text())['graphs']:
            out.append((b,g,False))
            if b*2!=n: out.append((n-b,g,True))
    return out
# |component|<=4 for soft spinors. With z=1, hard components at 0 and 1 are <=240,
# bracket l1 norm <= 6*240^2, so 2^320 dominates 2*32*5040*(6*240^2)^14.
B=1<<320
require(B>2*32*5040*(6*240**2)**14)
def cut(vals,h,w,n):
    offset=shift(h)
    for k in range(w-2*n+5-offset):
        row=[(x+B//2)%B-B//2 for x in vals]
        vals=[(x-r)//B for x,r in zip(vals,row)]
        if k+offset>=3+(h[0]!=h[1]) and any(row): yield row
    require(not any(vals),vals)
def vector(P,h,G):
    rev=[(y,x) for x,y in P]; s=[-a for a in h]
    return [0 if b!=h.count(-1) else graphsum(rev,s,g) if flip else graphsum(P,h,g) for b,g,flip in G]
def sample(G,w,n,pp):
    S=[(p,p) for p in (v() for _ in range(n-2))]
    a,b=v(),v()
    for h in product([1,-1],repeat=2):
        if pp:
            for m in range(n-1):
                sign=h+(1,)*m+(-1,)*(n-2-m)
                T=[(a,v()) for _ in range(m)]+[(v(),b) for _ in range(n-2-m)]
                P=shell(T,B,1)
                yield from cut(vector(P,sign,G),h,w,n)
                yield from cut(vector([(y,x) for x,y in P],tuple(-j for j in sign),G),h,w,n)
        else:
            P=shell(S,B,1)
            vals=[vector(P,h+soft,G) for soft in product([-1,1],repeat=n-2)]
            yield from cut(list(map(sum,zip(*vals))),h,w,n)
for w in range(8,15,2):
    tot=[0,0]
    for n in range(4,w//2+1):
        G=load(w,n)
        for pp,kind in enumerate(['static','pp']):
            R=[]
            expected=len(json.loads(Path(f'evidence/{kind}_{w}_{n}.json').read_text())['matrix'])
            for k in range(12):
                R+=list(sample(G,w,n,pp))
                d=rank(R)
                if d==len(G) or (k>=2 and d==expected): break
            print(w,n,kind,'fresh',d,'stored',expected)
            require(d==expected,w,n,kind)
            tot[pp]+=d
    print('weight',w,'static pp lower bounds',tot)
    require(tot=={8:[3,3],10:[7,1],12:[18,6],14:[41,8]}[w])
print('PASS new points, including reversed hard pair')
