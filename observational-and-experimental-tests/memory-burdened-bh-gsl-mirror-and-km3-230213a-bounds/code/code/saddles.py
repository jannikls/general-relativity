"""Exact LP certificates. Only active sets are guessed; all inequalities are tested."""
if not __debug__: raise SystemExit("run without -O")
from fractions import Fraction as Q
from pathlib import Path
rows = [[Q(v) for v in line.split()] for line in Path("data/mix.txt").read_text().splitlines()]
assert len(rows)==44 and all(len(r)==33 and min(r)>=0 and r[4]>0 for r in rows)
assert len({r[0] for r in rows})==44

def simplex(matrix):
    # Solve B x = 1 by rational pivoting, then normalize.
    a = [list(row)+[Q(1)] for row in matrix]
    for j in range(len(a)):
        k = next(k for k in range(j,len(a)) if a[k][j])
        a[j],a[k] = a[k],a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for k,r in enumerate(a):
            if k!=j: a[k] = [x-r[j]*y for x,y in zip(r,a[j])]
    x = [r[-1] for r in a]
    assert min(x)>0
    return [v/sum(x) for v in x]

pair = ([4000,30000],[0,21])
reduced = ([22000,23000,85000,100000],[9,19,20,21])
weak = ([6000,31000,32000,200000],[0,19,20,21])
def certify(label, support, skip=0, wide=False, factor=Q(1), table=False):
    masses,cuts = support
    J = range(skip,28)
    assert set(cuts)<=set(J) and len(masses)==len(cuts)
    R = {m:[v/(W if wide else 1)/(factor if j==0 else 1)*
            (Q(1113,1130) if table and j==20 else 1)
            for j,v in enumerate(p)] for m,k,i,a,W,*p in rows}
    B = [[R[m][j] for j in cuts] for m in masses]
    u = simplex(zip(*B))
    v = simplex(B)
    cols = {j:sum(x*R[m][j] for m,x in zip(masses,u)) for j in J}
    dual = {m:sum(y*r[j] for j,y in zip(cuts,v)) for m,r in R.items()}
    value = max(cols.values())
    assert value==min(dual.values())
    assert {j for j in J if cols[j]==value}==set(cuts)
    assert {m for m in R if dual[m]==value}==set(masses)
    single,mass = min((max(r[skip:]),m) for m,r in R.items())
    print(label, "V", value, "single", mass, single)
    print("u", *[str(m)+"="+str(x) for m,x in zip(masses,u)])
    print("v", *[str(j)+"="+str(x) for j,x in zip(cuts,v)])
    print("nearest inactive",min((x-value,m) for m,x in dual.items() if m not in masses),
          min((value-x,j) for j,x in cols.items() if j not in cuts))
    print("decimal",format(float(value),".12f"),format(float(single),".12f"))
    return value,single

full=certify("full",pair)
assert full[0]==Q(36115973728514780429644747802329,14160164010571891000000000000000)
omit=certify("omit all Grande",reduced,5)
assert omit==certify("omit first",reduced,1)
assert certify("Table III",pair,table=True)[0]==full[0]
certify("Table III without Grande",reduced,5,table=True)
certify("wide",([4000,1000000],[0,21]),wide=True)
for f in [Q(6,5),Q(2),Q(3)]:
    certify("ceiling x"+str(f),pair if f<2 else weak,factor=f)

# Ceiling multiplier at which a unit count first becomes feasible.
B = [[next(r[5+j] for r in rows if r[0]==m)/(3 if j==0 else 1)
      for j in weak[1]] for m in weak[0]]
v3 = simplex(B)
V3 = sum(a*b for a,b in zip(B[0],v3))
threshold = 3*(1+(V3-1)/v3[0])
assert 2<threshold<3
print("critical multiplier",threshold,format(float(threshold),".12f"))
assert certify("crossing",weak,factor=threshold)[0]==1
