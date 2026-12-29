"""Independent exact Bernstein and receipt checks. Python stdlib only."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import re
root = Path(__file__).resolve().parents[2]
r2 = root/"r2"
r3 = root/"r3"/"coupled"
if not __debug__:
    raise RuntimeError("Run without -O")


def scale(f, a):
    return [a*x for x in f]


def prod(f, g):
    v = [Q(0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            v[i+j] += x*y
    return v


def add(f, g):
    n = max(len(f), len(g))
    return [x+y for x, y in zip([*f, *([0]*(n-len(f)))], [*g, *([0]*(n-len(g)))])]


def derivative(f):
    return [1000*k*f[k] for k in range(1,len(f))]


def bounds(f):
    # Bernstein coefficients on x=1000a-434 in [0,1].
    n = len(f)-1
    v = [sum(Q(comb(i,j),comb(n,j))*f[j] for j in range(i+1)) for i in range(n+1)]
    return min(v), max(v)


def enclosure(token):
    a,b,p = map(int,re.fullmatch(r"\[(-?\d+),(-?\d+)\]e-(\d+)",token).groups())
    assert a<=b
    return Q(a,10**p),Q(b,10**p)


def report(name, pair):
    n = 10**12
    a = pair[0]*n
    b = -pair[1]*n
    i,j = a//1, -(b//1)
    print(f"{name} in [{i}, {j}] * 10^-12")


a = [Q(434,1000),Q(1,1000)]
a2 = prod(a,a)
b,d = Q(63,64),-4-Q(63,64)
C = d*d-4*b-3
L = add([C],a2)
eps = Q(1,10**14)
K = scale(prod(L,add([b*b],a2)),2/((1-b)*(3-b)*(b-d)))
source = (r3/"cert/branch.cpp").read_text().split("const V coefficients[]={")[1].split("};")[0]
P = list(zip(*[[Q(x) for x in re.findall(r'A\("([^"]+)"\)', row)] for row in source.strip().splitlines()],strict=True))
assert len(P)==4 and len(P[0])==8
beta = scale(prod(K,P[1]),-1)
dbeta = derivative(beta)
err = eps*bounds(K)[1]
slope_err = eps*(bounds(derivative(K))[1]+bounds(K)[1]/Q(".000002"))
for name, f, tol, lo, hi in [("beta", beta,err,".482186",".482234"),("dbeta/da",dbeta,slope_err,".01703",".01721")]:
    l,r = bounds(f)
    assert Q(lo)<l-tol<r+tol<Q(hi)
    report(name, (l-tol,r+tol))
for y in (b,1,3):
    divisor = prod(add([y*y],a2),L)
    numerator = add(prod(divisor,P[0]),scale(prod(a,add(L,a2)),-2))
    l,r = bounds(numerator)
    pad = eps*bounds(divisor)[1]
    assert l>pad or r < -pad
    report(f"(C+a²) Re[(r²+a²)omega - 2a Xi] at r={y}", (l-pad,r+pad))

rows = (r3/"results/branch.txt").read_text().splitlines()
assert len(rows)==25
v = []
last = Q(".434")
for i, line in enumerate(rows):
    key, *data = line.split()
    assert int(key)==i and len(data)==8
    center = Q(".434")+(2*i+1)*Q(".00002")
    row = list(map(enclosure,data))
    assert row[0][0]<=center<=row[0][1]
    assert center-Q(".000022") < last
    last = center+Q(".000022")
    assert row[6][1]+row[5][1] < 1 and row[7][0] > 1000
    v.append(row)
assert last>Q(".435")
for field, values in zip("beta slope spinmap wedge q residual angular".split(),list(zip(*v,strict=True))[1:]):
    report("retained "+field,(min(x for x,y in values),max(y for x,y in values)))

modes = (r2/"results/modes.txt").read_text().splitlines()
jobs = (r2/"cert/connect.jobs").read_text().splitlines()
wedge = (r2/"results/connect.txt").read_text().splitlines()
assert len(modes)==len(jobs)==len(wedge)==10
for i, (line,job,receipt) in enumerate(zip(modes,jobs,wedge,strict=True)):
    mode = line.split()
    assert mode[:3] == ["2",str(int(i==0)),str(int(i==7))]
    assert enclosure(mode[-1])[1]+enclosure(mode[-2])[1]<1
    box = list(map(enclosure,mode[3:8]))
    j,*coords = job.split()
    assert int(j)==i and all(Q(x)==l and u-l<=Q("2e-25") for x,(l,u) in zip(coords,box,strict=True))
    j,m,w = receipt.split()
    assert int(j)==i and enclosure(m)[0]>Q(".161") and enclosure(w)[0]>Q("3e-7")
    if i in (7,8):
        x,y = [a0*1000-434 for a0 in box[0]]
        if i==8:
            assert x <= 1 <= y
            x=y=Q(1)
        assert 0<=x<=y<=1
        errors = []
        for f,(lo,hi) in zip(P,box[1:],strict=True):
            l = sum(min(c*x**k,c*y**k) for k,c in enumerate(f))
            r = sum(max(c*x**k,c*y**k) for k,c in enumerate(f))
            errors.append(max(abs(hi-l),abs(r-lo)))
        upper = max(sum(errors[:2]),sum(errors[2:])/6)
        assert upper < eps
        print(f"row {i} scaled predictor error <= {1+int(upper*10**20)}e-20")
print("All 10 R2 connect boxes contain the mode coordinates.")
