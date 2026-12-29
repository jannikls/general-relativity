"""Recompute the drift from supplied torus-averaged fluxes, without a mode solver."""
if not __debug__: raise RuntimeError("Run without -O")
import csv
from collections import Counter
from decimal import Decimal as D
with open("tangency.csv",newline="") as stream:
    rows=list(csv.DictReader(stream))
groups=Counter(r["group"] for r in rows)
assert groups==dict(cusp25=8,cuspFree=17,fold12=9,fold25=12,fold13=6,triple=3)
print("EMRI data reduction",groups)
margins=[]
for row in rows:
    d=lambda name:D(row[name])
    rates=[d(k+'I')+d(k+'H') for k in 'ELQ']
    assert all(abs(f-d('F'+k))<D("1e-13") for k,f in zip('ELQ',rates))
    drift=-sum(f*d("nu"+k) for k,f in zip("ELQ",rates))
    assert abs(drift-d("nudot"))<D("1e-12") and drift<0
    if row["group"]!="triple":
        assert abs(d("nuQ"))<D('1e-7')
        slope=rates[1]/rates[0]
        critical=-d('nuE')/d('nuL')
        assert abs(slope-critical-d('margin'))<D('1e-12')
        margins.append(slope-critical)
        if row["name"]=="cusp":
            print(f"cusp a={d('a')} slope={slope:.5f} critical={critical:.5f} drift={drift:.5f}")
print(len(margins),"fold/cusp samples; smallest slope excess",min(margins))
assert min(margins)>D(".28")
print("All drifts negative, including three witness rows. No mode regeneration.")
