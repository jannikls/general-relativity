"""One fixed soft quadruple. Vary only the hard ray and polarization slots."""
from crossing import *
S=[((1,1),(1,1)),((2,-1),(2,-1)),((1,3),(1,3)),axis((1,2))]
def along(z,k):
    # L0=(1,z), L1=(k,1+zk). Invert a unit lower triangular shear.
    C=[((a,b-z*a),t) for (a,b),t in S]
    return [((a,b+z*a),t) for (a,b),t in close(C,k)]
out=Space(); rows=[]
for z in [0,-1]:
    A=factors(along(z,0)); B=factors(along(z,1))
    top=A[-1]*prod(y-x for x,y in zip(A[:-1],B[:-1]))
    assert top
    for hs in product((1,-1),repeat=6):
        pol=amps(along(z,k),hs)
        r=[int((p+0*k)[4-offset(hs)]) for p in pol]
        if out.add(r,[z,hs,top]):
            rows.append([top*v for v in r])
            print('z',z,'h',''.join('+' if h==1 else '-' for h in hs),'F14',top,'A4',r)
    if len(out)==7: break
assert len(out)==7 and det(rows)
print('det of stripped rows',det(out.raw))
print('det with F14',det(rows))
with open('evidence/fixed.json','w') as f:
    json.dump(dict(stripped=dict(matrix=out.raw,det=det(out.raw)),weighted=dict(matrix=rows,det=det(rows)),keys=out.keys),f)
