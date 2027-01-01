"""Cross-check every Horner coefficient with the computed determinant and export Z[t] for FLINT."""
if not __debug__: raise RuntimeError("Certification requires assertions.")
from rebuild import unique,require,eliminate,Q,json
import ast,re,sys
data=json.load(open('reference.json'),object_pairs_hook=unique)
rays=open('ref.txt').read()
f=open('poly.in','w')
for name,o in data.items():
    n=len(o['A'])
    rank,det=eliminate(o['A'])
    require(rank==n)
    w=[Q(x)*det for x in o['ratio']]
    require(all(x.denominator==1 for x in w))
    D=int(name[0]);k=o['step']
    match=re.search(r'^theorem ray_'+name+r' : rayData (\d) (\d) \((-?\d+)\) (\[.*\]) = (\d+) := by$',rays,re.M)
    d,step,head,tail,count=match.groups()
    require(int(d)==D and int(step)==k and int(count)==2*n-2*D+k*(len(w)-1))
    require(w[::-1]==[int(head)]+ast.literal_eval(tail))
    print(name,n,len(w),file=f)
    for r,s in zip(o['A'],o['B']):
        for a,b in zip(r,s):print(a,b,file=f)
    print(*w,file=f)
f.close()
require(len(data)==rays.count('theorem ray_')==45)
print('45/45 Horner polynomials matched every coefficient and count,',sum(len(o['ratio']) for o in data.values()),'supplied coefficients')
