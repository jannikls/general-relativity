"""Construct test inputs from the two Jacobi bases in the angular pencil."""
from locate import ang
from math import sqrt
import numpy as np
import json
pts=[("K","1/2","1/100"),("K","9/10","1/100"),("K","1/2","1/1000"),("R","0","1/2"),("R","0","9/10"),("R","1/1000","1/2"),
("B","1/2","1/2"),("B","3/10","4/5"),("B","7/10","1/2"),("B","4/5","3/10")]+[("E",a,None) for a in ("1/10","1/2","7/10","9/10","99/100","0")]
from fractions import Fraction
rows=[]
for w in ("1/100","1/10","1/2","2"):
    for i,(tag,a,q) in enumerate(pts):
        A=float(Fraction(a))
        Q=float(Fraction(q)) if q else sqrt(.99-A*A)
        e=ang(A,Q,float(Fraction(w)),n=60)
        p=e[e>0]; m=e[e<0][::-1]
        for L in [(m[0],p[0]),(m[1],p[2]),(p[0],m[2]),(m[0],p[1])][i%4]:
            rows.append([len(rows),tag,a,q,w,float(L),0])
for a,q,w,l,m in [('7/10','1/2','3/10',4,2),('7/10','1/2','1/10',-5,2),('4/5','1/2','1/2',4,-1),('4/5','1/2','3/4',6,3)]:
    rows.append([len(rows),'m',a,q,w,l,m])
print(json.dumps(rows,indent=1))
