from itertools import product,combinations
from functools import lru_cache
dirs=(0,0,2,3,3,1,2,1,1,2,1,3,3,2,0,0)
def parity(x):return sum((a%2)<<i for i,a in enumerate(x))
def color(x,a):
    return [dirs[parity(x)^s] for s in (0,3,5,6)].index(a)
def mov(x,i,d):return tuple(q+d*(i==j) for j,q in enumerate(x))
def square(x,i,j):
    return [(x,i),(mov(x,i,1),j),(mov(x,j,1),i),(x,j)]
@lru_cache(None)
def nb(v):
    x,i=v
    return tuple(next(w for w in square(y,i,j) if color(*w) in (1,2) and w!=v) for j in range(3) if j!=i for y in (x,mov(x,j,-1)))
reps=[(x,i) for x in product(range(2),repeat=3) for i in range(3) if color(x,i) in (1,2)]
def check():
    for x in product(range(2),repeat=3):
        for i in range(3):assert color(x,i)==color(mov(x,i,-1),i)
        for i,j in combinations(range(3),2):
            assert sorted(color(*w) for w in square(x,i,j))==[0,1,2,3]
    for v in reps:
        assert len(set(nb(v)))==4 and all(v in nb(w) for w in nb(v))
def verify_graph():
    check()
    # Choose edge-variable inversions so each fibre pair has opposite signs.
    t=lambda v:(parity(v[0]),v[1])
    s={}
    eq=[]
    for x in product(range(2),repeat=3):
        for i,j in combinations(range(3),2):
            (a,u),(b,v)=[(t(w),z) for w,z in zip(square(x,i,j),(1,1,-1,-1)) if color(*w) in (1,2)]
            eq.append((a,b,-u*v))
    for v in reps:
        s.setdefault(t(v),1)
        for _ in range(32):
            for a,b,z in eq:
                if a in s:s[b]=s[a]*z
                if b in s:s[a]=s[b]*z
    assert all(s[a]*s[b]==z for a,b,z in eq)
    return ''.join('+' if s[k]==1 else '-' for k in sorted(s))

def links(x,i):
    for j in range(3):
        if j!=i:
            for y in (x,mov(x,j,-1)):
                yield sorted(square(y,i,j),key=lambda p:color(*p))
labels=[(x,i) for x in product(range(2),repeat=3) for i in range(3) if color(x,i)==3]
def geometry():
    assert verify_graph()=="++--++++----"
    h=(-6,-5,-5)
    def height(x,i):return 2*sum(u*v for u,v in zip(h,x))+h[i]
    for v in reps:
        q=[height(*w)-height(*v) for w in nb(v)]
        assert all(q) and sum(x>0 for x in q)==2
        pairs=[(a,b) for a,b in combinations(nb(v),2) if (set(nb(a))&set(nb(b)))-{v}]
        assert len(pairs)<=2 and len(set(sum(pairs,())))==2*len(pairs)
        assert all(len(set(nb(a))&set(nb(b)))<=2 for a,b in pairs)
    for l in labels:assert len({b for a,b,c,d in links(*l)})==len({c for a,b,c,d in links(*l)})==4
