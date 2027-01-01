"""Check pairwise agreement across hosts and precisions on the exported records."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from pathlib import Path
from itertools import combinations
from contextlib import ExitStack
from flint import arb,ctx
import resource
ctx.threads=1
ctx.prec=640
nodes=['linuxA','linuxB','arm']
for leaf,rows,cols in [('evidence/spectrum',5040,5),('validated/interval',48,2),('validated/flux',24,2),('roots',2352,4)]:
    with ExitStack() as stack:
        files=[stack.enter_context((Path('results')/host/(leaf+str(bits)+'.dat')).open())
               for host in nodes for bits in (256,512)]
        headers = [next(f) for f in files]
        assert len(set(headers)) == 1
        idx=set()
        for row in zip(*files,strict=True):
            fields=[r.split() for r in row]
            assert all(len(x) == (13 if leaf.startswith("validated") else 5+cols) for x in fields)
            key=tuple(fields[0][:5])
            assert all(tuple(x[:5])==key for x in fields) and key not in idx
            idx.add(key)
            for j,column in enumerate(zip(*(x[5:5+cols] for x in fields),strict=True)):
                nums=[arb(v) for v in column]
                assert all(n.is_finite() for n in nums)
                if j==0 and leaf.endswith("flux"):
                    assert all(abs(x-y)<arb("1e-60") for x,y in combinations(nums,2))
                    continue
                assert all(x.overlaps(y) for x,y in combinations(nums,2)),(leaf,key,nums)
            if 'flux' in leaf or 'interval' in leaf:
                for f in fields:
                    assert len(f)==13 and all(arb(x)<arb("1e-45") for x in f[7:11])
                    assert arb(f[11])<arb("1e-90") and arb(f[12])<150
        assert len(idx)==rows
        print("PASS",leaf,rows,"keys,",rows*(cols-int(leaf.endswith("flux")))*15,"pairwise overlaps",flush=True)
print("rss_KiB",resource.getrusage(0).ru_maxrss)
