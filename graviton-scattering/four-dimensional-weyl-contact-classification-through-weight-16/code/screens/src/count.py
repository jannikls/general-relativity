"""Two integer character calculations. Output one row per helicity, including zeros."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from collections import defaultdict
from functools import cache
from itertools import product, combinations

@cache
def states(j):
    return tuple(product(range(-4-j,5+j,2), range(-j,j+1,2)))

# Unbounded multiset DP, updating field counts upwards for a fixed state.
def occupations():
    a = [[defaultdict(int) for _ in range(17-2*n)] for n in range(9)]
    a[0][0][0,0] = 1
    for j in range(11):
        for x,y in states(j):
            for n in range(1,9):
                for d in range(j,17-2*n):
                    dest = a[n][d]
                    for (i,k),v in a[n-1][d-j].items():
                        dest[i+x,k+y] += v
    return a

def constant_terms(table,a,b,d):
    @cache
    def coeff(j,x,y):
        ans = 0
        for k in range(d-j+1):
            t = table[b][d-j-k]
            ans += sum(v*t.get((y-h,x-i),0) for (i,h),v in table[a][k].items())
        return ans
    out = []
    for j in range(5):
        val = 0
        for subset in combinations(product((-1,1), repeat=2),j):
            x = -sum(i for i,_ in subset)
            y = -sum(k for _,k in subset)
            val += coeff(j,x,y)-coeff(j,x+2,y)-coeff(j,x,y+2)+coeff(j,x+2,y+2)
        out.append(val)
    return out

# Second method. Power sums, highest weights and Clebsch-Gordan rules.
@cache
def powers(n,k):
    if n==0:
        return {(0,0):1} if k==0 else {}
    z = defaultdict(int)
    for r in range(1,n+1):
        for j in range(k//r+1):
            for (i,h),v in powers(n-r,k-j*r).items():
                for x in range(-4-j,5+j,2):
                    for y in range(-j,j+1,2):
                        z[i+r*x,h+r*y] += v
    assert all(v%n==0 for v in z.values())
    return {p:v//n for p,v in z.items()}

@cache
def irrep(n,k):
    z = powers(n,k)
    out = []
    for (i,h),v in z.items():
        if i>=0 and h>=0:
            w = v-z.get((i+2,h),0)-z.get((i,h+2),0)+z.get((i+2,h+2),0)
            assert w>=0
            if w: out.append((i,h,w))
    return out

def couples(u,v,w):
    return abs(u-v)<=w<=u+v and (u+v-w)%2==0

def fusion(a,b,d):
    ext = [[(0,0)],[(1,1)],[(0,2),(2,0)],[(1,1)],[(0,0)]]
    return [sum(c*f for x,y in terms for k in range(d-j+1)
                for i,h,c in irrep(a,k) for v,u,f in irrep(b,d-j-k)
                if couples(i,u,x) and couples(h,v,y)) for j,terms in enumerate(ext)]

if __name__=="__main__":
    table = occupations()
    print("weight","m","d","a","b","E0","E1","E2","E3","E4","dim",sep="\t")
    for w in range(6,17,2):
        for m in range(3,w//2+1):
            for b in range(m+1):
                a,d = m-b,w-2*m
                t = constant_terms(table,a,b,d)
                assert t==fusion(a,b,d) and min(t)>=0
                n = sum(t[::2])-sum(t[1::2])
                assert n>=0
                print(w,m,d,a,b,*t,n,sep="\t")
