if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
import csv
from pathlib import Path
from fractions import Fraction as F
def fmt(x):
    return str(x//10**9)+'.'+str(x%10**9).zfill(9)
rows=list(csv.reader(open('data/cover.csv')))[1:]
assert len(rows)==45
print(r"""# Continuous spin cover at both poles

At \(a>0\), multiply the optical coefficient by \(a^3(1+a^2)^{3/2}\). The last column is a lower bound for this scaled coefficient. All entries use adverse endpoints from the six fresh runs. The [machine-readable table](data/cover.csv) gives integer nanounits. Each spin interval is closed for enclosure purposes. The first interval is applied only at positive spins.

| Row | Spin | Credited / tested | Gain ≥ | Loss +2 ≤ | Loss −2 ≤ | N ≥ |
|---:|---|---:|---:|---:|---:|---:|""")
last=F(0)
for i,l,h,g,p,m,n,u,k in rows:
    assert F(l)==last and F(l)<F(h)
    last=F(h)
    values=list(map(int,[g,p,m,n]))
    assert values[0]-values[1]-values[2]==values[3]
    print('|',i,'| ['+l+', '+h+'] |',u+'/'+k,'|',' | '.join(map(fmt,values)),'|')
assert last==F(12,37)
print(r"""
## Overlap

The first 20 cells have width \(1/100\). The next 24 have width \(1/200\). Row 44 closes the interval from \(8/25\) to \(12/37\). Rows 34–44 use the bisected frequency panels. They retain the same spin boundaries.

The seam \(1580/6341\) lies strictly inside row 29. With \(d=6141/6341\) its deformation is \(400/6141\). At \(12/37\) one has \(d=35/37\) and \(\alpha=4/35\). By [the Lean proof](lean/JoinAxis.lean),
\[
 (0,12/37] \cup [1580/6341,1)=(0,1).
\]
We apply the high-spin estimate to the same unscaled coefficient. The inherited floor is \(C\ge0.013296\), with the assumptions of [the latitude theorem](lean/LatitudeCover.lean).
""")
