if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
"""Direct finite group average by pairs of cycle types, exact over Z."""
from collections import Counter
from functools import cache
from math import factorial,prod
import json,re,csv
from pathlib import Path
if not __debug__: raise SystemExit('enable assertions')
@cache
def types(n, cap=9):
    if n==0: return [()]
    return [(v,)+p for v in range(1,min(cap,n)+1) for p in types(n-v,v)]
def permutations_of_type(p):
    return factorial(sum(p))//prod(factorial(k)*r**k for r,k in Counter(p).items())
@cache
def profile(t):
    if not t: return {0:1}
    (r,j),*sub=t
    out=Counter()
    for x,v in profile(tuple(sub)).items():
        for y in range(-j,j+1,2): out[x+r*y]+=v
    return dict(out)
def split(lengths,n):
    if not lengths:
        if n==0: yield ()
        return
    r=lengths[0]
    for j in range(n//r+1):
        for t in split(lengths[1:],n-j*r): yield (j,)+t
@cache
def raw(a,b,d):
    if d<0: return {}
    # Only small weights requested, no Laurent product of two full characters.
    acc=Counter()
    for A in types(a):
        for B in types(b):
            q=permutations_of_type(A)*permutations_of_type(B)
            for spec in split(A+B,d):
                lr=[profile(tuple(sorted((r,j+4*((i<len(A))==left)) for i,(r,j) in
                        enumerate(zip(A+B,spec))))) for left in (True,False)]
                for x in range(d%2,5,2):
                    for y in range(d%2,5,2):
                        acc[x,y]+=q*lr[0].get(x,0)*lr[1].get(y,0)
    den=factorial(a)*factorial(b)
    assert all(v%den==0 for v in acc.values())
    return {k:v//den for k,v in acc.items()}
def boxes(w,m,b):
    for k,i,j in [(0,0,0),(1,1,1),(2,2,0),(2,0,2),(3,1,1),(4,0,0)]:
        u=raw(m-b,b,w-2*m-k)
        yield [u.get((x,y),0) for y in [j,j+2] for x in [i,i+2]]
def project(rows):
    a,b,c,d,e,f=[i-j-k+l for i,j,k,l in rows]
    return a,b,c+d,e,f
def tsv(name):
    with open('screens/data/'+name+'.tsv') as f: return list(csv.DictReader(f,delimiter='\t'))
def verify():
    dims={}
    screens={tuple(int(z[i]) for i in ['weight','m','b']):tuple(map(int,list(z.values())[5:])) for z in tsv('counts')}
    lean=Path('screens/lean/Classification.lean').read_text()
    boxes_lean={}
    for key,s in re.findall(r'def s_([0-9_]+) : Sector := ⟨(.*?)⟩\ntheorem',lean,re.S):
        data=list(map(int,re.findall(r'\d+',s)))
        k=tuple(map(int,key.split('_')))
        assert tuple(data[:3])==k and data[3]==k[0]-2*k[1]
        boxes_lean[k]=data[4:29]
        w,m,b=k
        if data[28]:
            tag='_'.join(map(str,(w,m,min(b,m-b))))
            assert s.endswith('V_F_'+tag+', V_A_'+tag)
        else: assert s.endswith('[], []')
    for w in range(6,19,2):
        for m in range(3,w//2+1):
            row=[]
            for b in range(m+1):
                k=w,m,b
                u=list(boxes(*k))
                v=project(u)
                n=sum(v[::2])-sum(v[1::2])
                assert min(*v,n)>=0
                if w<=16: assert screens.pop(k)==(*v,n)
                if 8<=w<=16: assert boxes_lean.pop(k)==sum(u,[])+[n]
                dims[k]=n
                row.append(n)
            print('dimension',w,m,row,sum(row))
    assert not screens and not boxes_lean
    for host in ['seed73','seed37']:
        tbl=json.loads(Path('planes/evidence',host,'chars.json').read_text())
        assert {(w,m,b):v for w,m,row in tbl for b,v in enumerate(row)}=={k:v for k,v in dims.items() if k[1]>=4}
    print('Independent cycle average matches both character tables, every exterior grade and every Lean box')
    return dims
if __name__=='__main__': verify()
