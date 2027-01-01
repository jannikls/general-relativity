if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
from grav2 import *
import json
print('prime',p)
bgcheck()
for E,pairs in [
 ((-1,0,1),[(2,2),(3,2),(4,2),(4,4),(5,2),(6,6),(1,1),(2,1),(3,3)]),
 ((0,3,10),[(2,2),(3,2),(4,2),(4,4)]),
 ((1,3,4),[(5,4)])]:
    for l,m in pairs:
        B,Y=flip(E,m,l,2*l,2*l+4,0)
        i=[a for a,(j,t,s) in enumerate(B) if j in (3,4) and t+s==3*l]
        rk=nmod_mat(len(i),Y.shape[1],[int(z) for z in Y[i].flat],p).rank() if Y.shape[1] else 0
        assert rk==(0 if m%2 else 2)
print('modular replay PASS')
