"""Colour assignments up to renaming, adjacent colours distinct. Integer vector proof audit."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from itertools import product,combinations
def words(n,w=()):
    if len(w)==n:
        yield w
        return
    for k in range(max(w,default=-1)+2):
        if not w or w[-1]!=k: yield from words(n,w+(k,))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def check(w):
    n=len(w)+1
    zero=[0]*(max(w)+2)
    a=[zero]+[[1]+[int(j==i) for j in range(len(zero)-1)] for i in w]+[zero]
    d=[[x-y for x,y in zip(a[i+1],a[i])] for i in range(n)]
    v={(i,j):-dot(d[i],d[j]) for i,j in combinations(range(n),2)}
    assert all(dot(u,u)==2 for u in d)
    assert all(sum(z for e,z in v.items() if i in e)==2 for i in range(n))
    for s in product([-1,1],repeat=n):
        cut=sum(z for (i,j),z in v.items() if s[i]!=s[j])
        b=[sum(s[i]*d[i][j] for i in range(n)) for j in range(len(zero))]
        assert cut>=0 and dot(b,b)==4*cut
        if s.count(-1)==1: assert cut==2
        if not cut:
            assert s[0]==s[-1]
            power=s.count(-1)+sum(z for (i,j),z in v.items() if s[i]<0)
            assert power%2==0
total=0
for n in range(1,8):
    count=0
    for w in words(n): check(w);count+=1
    total+=count
    print(n,count)
print('total',total);assert total==279
