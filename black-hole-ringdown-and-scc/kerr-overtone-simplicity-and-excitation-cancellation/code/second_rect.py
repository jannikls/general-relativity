"""Re-pivot determinant at j=5, change upper cutoffs and count
crossings of a fixed sector seam instead of summing quarter turns."""
from second_panels import *
import rectangle as r
r.j=5
r.maxN=4000
step0=r.step
def step(w,N):return step0(w,N+80)
r.step=step
if __name__=='__main__':
    r.interior()
    with Pool(7) as p:seq=sum(p.map(r.edge,itertools.product(range(4),range(32))),[])
    assert all(len(e)==24 for e in seq)
    winds=[]
    for a in zip(*seq):
        changes=list(zip(a,a[1:]+a[:1]))
        assert all(abs(x-y)!=2 for x,y in changes)
        vals=[changes.count((x,(x+1)%4))-changes.count(((x+1)%4,x)) for x in range(4)]
        assert len(set(vals))==1
        winds.append(vals[0])
    print('independent split',r.j,'pieces',len(seq),'winds',winds,'sum',sum(winds))
    assert sum(winds)==8
