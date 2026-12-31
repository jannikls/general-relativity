"""Integers only. Newton recursion and exterior translation subtraction."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from functools import cache
from collections import defaultdict
from itertools import product
import json
@cache
def sym(n,d):
    if n==0: return {(0,0):1} if d==0 else {}
    row=defaultdict(int)
    for r in range(1,n+1):
        for j in range(d//r+1):
            rest=sym(n-r,d-r*j)
            for x,y in product(range(-4-j,5+j,2),range(-j,j+1,2)):
                for (u,v),m in rest.items():
                    row[u+r*x,v+r*y]+=m
    assert all(v%n==0 for v in row.values())
    return {k:v//n for k,v in row.items()}
def dim(a,b,d):
    s=0
    for bits in product((0,1), repeat=6):
        l=sum(bits[:4])
        i,j=(2*bits[4]+bits[0]+bits[1]-bits[2]-bits[3],
             2*bits[5]+bits[0]-bits[1]+bits[2]-bits[3])
        for e in range(d-l+1):
            A,B=sym(a,e),sym(b,d-l-e)
            s+=(-1)**sum(bits)*sum(v*A.get((-y-i,-x-j),0) for (x,y),v in B.items())
    return s
if __name__=='__main__':
    data=[]
    for w in range(8,19,2):
        sums=[]
        for n in range(4,w//2+1):
            row=[dim(n-b,b,w-2*n) for b in range(n+1)]
            assert row==row[::-1] and min(row)>=0
            print(w,n,row,sum(row))
            sums.append(sum(row))
            data.append([w,n,row])
        print(w,sums,sum(sums))
    with open('chars.json','w') as f: json.dump(data,f,indent=1)
