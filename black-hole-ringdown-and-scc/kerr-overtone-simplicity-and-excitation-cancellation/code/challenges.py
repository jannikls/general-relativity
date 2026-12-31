"""Negative controls on copied inputs in memory only."""
from second_panels import *
from samples import path
import band,cover
def reject(tag,fn):
    try:fn()
    except AssertionError as error:
        import traceback
        frame=traceback.extract_tb(error.__traceback__)[-1]
        print(tag,'rejected at',Path(frame.filename).name,frame.lineno,frame.line)
    else:raise RuntimeError('accepted '+tag)
a=chain.readrow(path(0)[0])
b=chain.readrow(path(0)[1])
d=chain.readrow(path(1)[1])
assert a[1]==b[0]==d[0]
chain.glue(a,b)
reject('one-unit gap',lambda:chain.glue(a,(b[0]+1,*b[1:])))
reject('wrong branch, individually valid',lambda:chain.glue(a,d))
reject('angular shift only',lambda:chain.glue(a,(*b[:4],b[4]+1,*b[5:])))
row=path(5)[0]
row[2]=row[4]='12'
reject('shallow tail',lambda:chain.readrow(row))
def collision():
    import itertools
    # Exercise the actual pair test with duplicate frequencies on the first cell.
    from unittest.mock import patch
    orig=itertools.combinations
    def pairs(xs,n):
        return orig([xs[0],xs[0],*xs[2:]],n)
    raw=[cover.audit(n) for n in range(8)]
    with patch.object(cover.itertools,'combinations',pairs):
        cover.joint(raw)
reject('coincident modes',collision)
nodes=list(csv.reader(open(core.ROOT/'bandnodes.csv')))[1:]
L={int(r[0]):C(r[7],r[8]).log() for r in nodes}
band.lift(L)
L[band.base+1]+=2*I*R.pi()
reject('one sheet off',lambda:band.lift(L))
